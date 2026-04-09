
process COMBINE_REPORTS {
    tag { "combine_reports" }
    cache true
    publishDir "${params.project_dir}/combine_reports", mode: 'copy'

    input:
    path htseq_reports
    path samplesheet

    output:
    path "combined.HTseq_report", emit: htseq_report
    path "combined.FPKM_matrix", emit: fpkm_matrix, optional: true
    path samplesheet, emit: metadata

    script:
    """
    set -euo pipefail
    module purge || true
    module load Python || module load python || true

    # Use enhanced combine script for both featureCounts and Cufflinks
    python3 ${baseDir}/bin/combine_quantifications.py \\
        --data-folder ${params.project_dir} \\
        --samplesheet ${samplesheet} \\
        --output-prefix combined
    
    # Fallback: if no FPKM matrix was created, create empty file to satisfy output
    if [ ! -f "combined.FPKM_matrix" ]; then
        touch combined.FPKM_matrix
    fi
    """
}