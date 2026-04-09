
process DIFFERENTIAL_EXPRESSION {
    tag { "DGE_${mode}" }
    cache true
    errorStrategy 'retry'
    publishDir "${params.project_dir}/DGE", mode: 'copy'
    stageInMode 'copy'

    input:
    tuple val(mode), path(counts), path(metadata)
    path config_file
    path annotation_file
    path gff_file
    path dge_script

    output:
    path "*_analysis"

    script:
    def opt = []
    if (params.dge_run_cre_curation)   opt << '--runCREcuration'
    if (params.dge_cre_background_sets)opt << '--creBackgroundSets'
    if (params.dge_interactive_plots)  opt << '--interactivePlots'
    if (params.dge_run_gsea)           opt << '--runGSEA'
    if (params.dge_run_csgsea)         opt << '--runCSGSEA'
    if (params.dge_te_significant_only)opt << '--TE_significant_only'
    def optional_args_str = opt.join(' ')

    def output_dir = (mode == 'RNA') ? "RNA_DGE_analysis" : ((mode == 'RPF') ? "RPF_DGE_analysis" : "TE_analysis")
    

    """
    set -euo pipefail
    module purge || true
    module load R || true

    # Materialize the script locally, resolving any symlink across mounts
    cp -L "${dge_script}" ./dge_run.R
    # Ensure modular components are available in the work dir so the driver can source them
    cp -L "${baseDir}/bin/diff_core.R" ./ || true
    cp -L "${baseDir}/bin/diff_io_annotations.R" ./ || true
    cp -L "${baseDir}/bin/diff_analysis.R" ./ || true
    cp -L "${baseDir}/bin/diff_plots.R" ./ || true
    cp -L "${baseDir}/bin/diff_pathways.R" ./ || true
    chmod +x ./dge_run.R || true

    # Run and capture output to detect specific zero-counts condition from DESeq2
    {
      Rscript ./dge_run.R \
          --counts "${counts}" \
          --metadata "${metadata}" \
          --outdir "${output_dir}" \
          --assayTypeToSelect "${mode}" \
          --contrastFactor "${params.dge_contrast_factor}" \
          --contrastNumerator "${params.dge_contrast_numerator}" \
          --contrastDenominator "${params.dge_contrast_denominator}" \
          --gffFile "${gff_file}" \
          --customAnnotationFile "${annotation_file}" \
          --configFile "${config_file}" \
          --assayTypeColumn "${params.dge_assay_type_col}" \
          --sampleColumn "${params.dge_sample_column}" \
          --keyType "${params.dge_key_type}" \
          --orgDb "${params.dge_org_db}" \
          --markerGenes "${params.dge_marker_genes}" \
          --cores "${task.cpus}" \
          --padj "${params.dge_padj}" \
          --lfc "${params.dge_lfc}" \
          --teLineShift "${params.dge_te_line_shift}" \
          --heatmapCategories "${params.dge_heatmap_categories}" \
          --pathwayCategories "${params.dge_pathway_categories}" \
          --csgseaCategories "${params.dge_csgsea_categories}" \
          --topNPathways "${params.dge_top_n_pathways}" \
          --crePadjThresholds "${params.dge_cre_padj_thresholds}" \
          --creLfcThresholds "${params.dge_cre_lfc_thresholds}" \
          --filterMethod "${params.dge_filter_method}" \
          ${optional_args_str}
    } 2>&1 | tee dge.log
    status=\${PIPESTATUS[0]}
    if [ "\$status" -ne 0 ]; then
        if grep -q "All selected samples have zero total counts" dge.log; then
            echo "DEG: No counts available for mode=${mode}; creating placeholder output and continuing." >&2
            mkdir -p "${output_dir}"
            echo "no_results: true" > "${output_dir}/_EMPTY.txt"
            exit 0
        fi
        exit "\$status"
    fi
    """
}