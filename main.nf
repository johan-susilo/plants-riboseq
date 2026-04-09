#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/* ========================================================================================
 * MODULE INCLUDES
 * ======================================================================================*/
include { PREFETCH }                from './modules/prefetch.nf'
include { TRIM_DEPLETE }            from './modules/trim_deplete.nf'
include { MAP_STAR }                from './modules/map_star.nf'
include { RIBO_QC }                 from './modules/ribo_qc.nf'
include { RNA_QC }                  from './modules/rna_qc.nf'
include { QUANTIFY }                from './modules/quantify.nf'
include { COMBINE_REPORTS }         from './modules/combine_reports.nf'
include { PCA }                     from './modules/pca.nf'
include { DIFFERENTIAL_EXPRESSION } from './modules/differential_expression.nf'
include { MULTIQC }                 from './modules/multiqc.nf'

/* ========================================================================================
 * WORKFLOW
 * ======================================================================================*/

workflow {

    def run_prefetch = params.run_prefetch
    def run_trim     = params.run_trim
    def run_map      = params.run_map
    def run_ribo_qc  = params.run_ribo_qc
    def run_quantify = params.run_quantify
    def run_combine  = params.run_combine
    def run_pca      = params.run_pca
    def run_dge      = params.run_dge

    // 2. Initialize the main sample channel from your CSV file
    ch_samples = Channel
        .fromPath(params.input)
        .splitCsv(header: true)
        // Adjust 'row.sra' below if your CSV header is named differently (e.g., row.sample or row.Run)
        .map { row -> tuple(row, row.sra) } 

    // 3. Define the Differential Expression modes (e.g., by 'condition' or 'stress')
    // This fixes the missing ch_dge_modes error
    ch_dge_modes = Channel.of('condition')

    if (run_prefetch) {
        if (params.skip_prefetch) {
            log.info "Skipping Prefetch. Matching local FASTQ files to sample sheet..."
            ch_for_trim = ch_samples.map { meta, sra_id ->
                def patterns = [
                    "${sra_id}_1.fastq", "${sra_id}_R1.fastq", "${sra_id}.fastq",
                    "${sra_id}_1.fastq.gz", "${sra_id}_R1.fastq.gz", "${sra_id}.fastq.gz"
                ]
                def found = patterns.findResult { p -> 
                    def f = file("${params.data_dir}/${p}")
                    f.exists() ? f : null 
                }
                if (found == null)
                    error "FATAL: Could not find FASTQ for SRA '${sra_id}' in ${params.data_dir}"
                tuple(meta, found)
            }
        } else {
            log.info "Running Prefetch..."
            PREFETCH(ch_samples)
            ch_for_trim = PREFETCH.out.fastq.map { meta, fq -> tuple(meta, (fq instanceof Path) ? fq : (fq.sort()[0])) }
        }
    } else {
        ch_for_trim = ch_samples.map { meta, sra_id ->
            // Search common FASTQ patterns (both .fastq and .fastq.gz)
            def patterns = [
                "${sra_id}_1.fastq", "${sra_id}_R1.fastq", "${sra_id}.fastq",
                "${sra_id}_1.fastq.gz", "${sra_id}_R1.fastq.gz", "${sra_id}.fastq.gz"
            ]
            def found = patterns.findResult { p -> 
                def f = file("${params.data_dir}/${p}")
                f.exists() ? f : null 
            }
            if (found == null)
                error "FATAL: Could not find FASTQ for SRA '${sra_id}' in ${params.data_dir}"
            tuple(meta, found)
        }
    }

    if (run_trim) {
        TRIM_DEPLETE(ch_for_trim)
        ch_for_map = TRIM_DEPLETE.out.trimmed_fastq
    } else {
        log.info "Skipping trim. Using existing depleted FASTQ files..."
        ch_for_map = ch_samples.map { meta, sra ->
            def f = file("${params.project_dir}/${meta.id}/${meta.id}.depleted.fastq")
            if (!f.exists()) error "Cannot find depleted FASTQ for ${meta.id} at ${f}"
            tuple(meta, f)
        }
    }

    if (run_map) {
        MAP_STAR(ch_for_map)
        ch_from_map = MAP_STAR.out.bam
    } else {
        log.info "Skipping map. Using existing BAM files..."
        ch_from_map = ch_samples.map { meta, sra ->
            def bamPath = (meta.assay == 'RNA') ?
                file("${params.project_dir}/${meta.id}/mapping_rna/${meta.id}.bam") :
                file("${params.project_dir}/${meta.id}/mapping/${meta.id}.bam")
            def f = bamPath
            if (!f.exists()) error "Cannot find BAM file for ${meta.id} at ${f}"
            tuple(meta, f)
        }
    }

    def ch_mapped_bams = ch_from_map.branch { meta, bam ->
        rpf: meta.assay == 'RPF'
        rna: meta.assay == 'RNA'
    }

    if (run_ribo_qc) {
        // Run QC on RPF BAMs but DO NOT replace the BAMs used for quantification
        def ch_rpf_for_ribo = ch_mapped_bams.rpf.map { meta, bam -> tuple(meta, bam, file(params.ref_gtf)) }
        RIBO_QC(ch_rpf_for_ribo)
        // Quantification for RPF will use genomic BAMs (from MAP_STAR) to ensure sufficient counts
        ch_for_quant_rpf = ch_mapped_bams.rpf
        // Also run RNA metacoverage QC on RNA samples for flatness check
        //def ch_rna_for_rna_qc = ch_mapped_bams.rna.map { meta, bam -> tuple(meta, bam, file(params.ref_gtf)) }
        //RNA_QC(ch_rna_for_rna_qc)
    } else {
        log.info "Skipping ribo_qc. Using mapped BAMs directly for RPF quantification..."
        ch_for_quant_rpf = ch_mapped_bams.rpf
    }

    if (run_quantify) {
        def ch_for_quant_rna = ch_mapped_bams.rna.map { meta, bam -> tuple(meta, bam, file(params.ref_gtf)) }
        def ch_for_quant_rpf_final = ch_for_quant_rpf.map { meta, bam -> tuple(meta, bam, file(params.ref_gtf)) }
        def ch_for_quant = ch_for_quant_rna.concat(ch_for_quant_rpf_final)
        QUANTIFY(ch_for_quant)
        ch_from_quantify = QUANTIFY.out.counts
    } else {
        log.info "Skipping quantify. Using existing count files..."
        ch_from_quantify = ch_samples.map { meta, sra ->
            def f = file("${params.project_dir}/${meta.id}/counts/${meta.id}_counts.txt")
            if (!f.exists()) error "Cannot find count file for ${meta.id} at ${f}"
            tuple(meta, f)
        }
    }

    if (run_combine) {
        def ch_for_combine_counts = ch_from_quantify.map { it[1] }.collect()
        COMBINE_REPORTS(ch_for_combine_counts, file(params.input))
    }

    if (run_pca) {
        PCA(COMBINE_REPORTS.out.htseq_report, COMBINE_REPORTS.out.metadata)
    }

    if (run_dge) {
        // Allow overriding the metadata CSV for DGE via params.dge_metadata_file; fallback to params.input
        def dge_metadata_path = file(params.dge_metadata_file ?: params.input)

        def ch_combined_reports = COMBINE_REPORTS.out.htseq_report.combine(
            Channel.fromPath(dge_metadata_path).map { path -> path }
        )

        def ch_for_dge = ch_dge_modes
            .combine(ch_combined_reports)
            .map { mode, counts, metadata -> tuple(mode, counts, metadata) }

        def config_file     = file(params.dge_config_file)
        // Robust GAF selection across Ensembl/root reference folders
        def gaf_candidates = [] as List
        if (params.dge_custom_annotation_file) {
            gaf_candidates << file(params.dge_custom_annotation_file)
        }
        gaf_candidates << file("${params.ref_dir}/ensembl/gene_association.tair")
        gaf_candidates << file("${params.ref_dir}/gene_association.tair")
        def annotation_file = gaf_candidates.find { it.exists() }
        if (!annotation_file) {
            log.warn "No custom GAF found at candidates: ${gaf_candidates*.toString().join(', ')}. Passing empty path to R (will fallback to GFF/OrgDb)."
            annotation_file = file('.') // harmless existing dir; R will detect invalid file and fallback
        } else {
            log.info "Using custom GAF: ${annotation_file}"
        }
        def gff_file        = file(params.ref_gff)

        DIFFERENTIAL_EXPRESSION(ch_for_dge, config_file, annotation_file, gff_file, file("${baseDir}/bin/differential_nextflow.R"))
    }


    if (params.run_aggregate_multiqc) {
        // Run aggregate MultiQC at the very end: after quantify has completed
        def aggregate_trigger = (run_quantify ? QUANTIFY.out.counts.collect() : Channel.of(true))
        def aggregate_project = Channel.fromPath(params.project_dir)
            .combine(aggregate_trigger)
            .map { pair -> pair[0] }
        MULTIQC(aggregate_project)
    }
}