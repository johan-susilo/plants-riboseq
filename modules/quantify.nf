
process QUANTIFY {
    tag { "${meta.id}" }
    publishDir "${params.project_dir}/${meta.id}/quantification", mode: 'copy'

    input:
    tuple val(meta), path(bam), path(gtf)

    output:
    tuple val(meta), path("*_counts.txt"), emit: counts
    path "*_counts.txt.summary", emit: summary
    path "*_genes.fpkm_tracking", emit: genes_fpkm, optional: true
    path "*_isoforms.fpkm_tracking", emit: isoforms_fpkm, optional: true
    path "*_transcripts.gtf", emit: transcripts_gtf, optional: true
    path "*_genes_rpkm_summary.txt", emit: rpkm_summary, optional: true
    path "featurecounts/*", emit: featurecounts_dir, optional: true
    path "cufflinks/*", emit: cufflinks_dir, optional: true

    script:
    // Determine strandness with override support
    def overrideStrand = null
    if (params.sample_overrides instanceof List) {
        overrideStrand = params.sample_overrides.find { it.id == meta.id }?.strandness
    }
    def strandVal = (overrideStrand != null ? overrideStrand : (meta.strandness != null ? meta.strandness : params.strand_param_default)).toString()
    """
    set -euo pipefail
    
    # Use enhanced quantification script with both featureCounts and Cufflinks
    quantify_features.sh \\
        "${bam}" \\
        "${gtf}" \\
        "${meta.assay}" \\
        "${meta.id}" \\
        "${strandVal}" \\
        "${task.cpus}"

    # Organize outputs into proper directory structure
    mkdir -p featurecounts cufflinks
    
    # Move featureCounts outputs
    if [ -f "${meta.id}_counts.txt" ]; then
        cp ${meta.id}_counts.txt featurecounts/
        cp ${meta.id}_counts.txt.summary featurecounts/
    fi
    
    # Move Cufflinks outputs
    if [ -f "${meta.id}_genes.fpkm_tracking" ]; then
        cp ${meta.id}_genes.fpkm_tracking cufflinks/
    fi
    if [ -f "${meta.id}_isoforms.fpkm_tracking" ]; then
        cp ${meta.id}_isoforms.fpkm_tracking cufflinks/
    fi
    if [ -f "${meta.id}_transcripts.gtf" ]; then
        cp ${meta.id}_transcripts.gtf cufflinks/
    fi
    if [ -f "${meta.id}_genes_rpkm_summary.txt" ]; then
        cp ${meta.id}_genes_rpkm_summary.txt cufflinks/
    fi

    # Copy organized results to project directory
    mkdir -p ${params.project_dir}/${meta.id}/quantification
    cp -r featurecounts ${params.project_dir}/${meta.id}/quantification/ 2>/dev/null || true
    cp -r cufflinks ${params.project_dir}/${meta.id}/quantification/ 2>/dev/null || true
    cp *_quantification_summary.txt ${params.project_dir}/${meta.id}/quantification/ 2>/dev/null || true

    # Create featureCounts assignment summary plot
    module load R || true
    if [ -f "${meta.id}_counts.txt.summary" ]; then
        Rscript ${baseDir}/bin/plot_featurecounts_summary.R \\
            "${meta.id}_counts.txt.summary" \\
            "featureCounts summary - ${meta.id}" \\
            "${meta.id}.featureCounts.summary.pdf" || true
        cp "${meta.id}.featureCounts.summary.pdf" featurecounts/ 2>/dev/null || true
        cp "${meta.id}.featureCounts.summary.pdf" ${params.project_dir}/${meta.id}/quantification/featurecounts/ 2>/dev/null || true
    fi
    """
}