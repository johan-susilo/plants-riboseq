
process RIBO_QC {
    tag { "${meta.id}" }
    publishDir "${params.project_dir}", mode: 'copy'

    input:
    tuple val(meta), path(bam), path(gtf)

    output:
    path "*.pdf", optional: true
    path "*_ribowaltz_enhanced_summary.txt", optional: true
    path "*_psite_offsets.tsv", optional: true

    script:
    // Use sample.csv RPF parameters with fallback to config defaults
    def minLen = (meta.rpf_min != null && meta.rpf_min != '') ? meta.rpf_min.toString() : params.prf_len_min.toString()
    def maxLen = (meta.rpf_max != null && meta.rpf_max != '') ? meta.rpf_max.toString() : params.prf_len_max.toString()
    """
    set -euo pipefail
    module purge || true
    # Ensure R 4.2.x to match installed riboWaltz/rlang
    module load R/4.2.1 || module load R-4.2.1 || module load R/4.2 || module load R || true
    
    module load samtools || true

    echo "RIBO_QC: sample=${meta.id}"
    echo "RIBO_QC: bam=${bam}"
    echo "RIBO_QC: gtf=${gtf}"
    echo "RIBO_QC: min_len=${minLen} max_len=${maxLen}"


    # Ensure BAM is indexed for Rsamtools/riboWaltz
    if [ ! -f "${bam}.bai" ]; then
        echo "Indexing BAM: ${bam}"
        samtools index ${bam}
    fi

  # With per-sample publishing, transcriptome BAM (if produced) resides under mapping folder for RPF
  TX_BAM_PATH="${params.project_dir}/${meta.id}/mapping/${meta.id}.tx.bam"
  TX_ARG=""
  if [ -f "\$TX_BAM_PATH" ]; then
      echo "RIBO_QC: using transcriptome BAM for offsets: \$TX_BAM_PATH"
      TX_ARG="--tx_bam \$TX_BAM_PATH"
  fi

    # Run ribo_qc.R and capture logs for debugging; avoid --quiet so errors surface
    if [ -n "\$TX_BAM_PATH" ] && [ -f "\$TX_BAM_PATH" ]; then
        echo "RIBO_QC: invoking ribo_qc.R with transcriptome BAM"
        Rscript --vanilla --no-save --no-restore ${baseDir}/bin/ribo_qc.R \
            --tx_bam "\$TX_BAM_PATH" \
            --gtf ${gtf} \
            --outdir . \
            --sample ${meta.id} \
            --min_len ${minLen} \
            --max_len ${maxLen} \
            --save_rdata 2>&1 | tee ribo_qc.log
    else
        echo "RIBO_QC: WARNING - no transcriptome BAM found, skipping riboQC"
        echo "Expected transcriptome BAM at: \$TX_BAM_PATH"
        echo "riboQC simplified requires transcriptome BAM for proper analysis"
        exit 1
    fi

    # Organize riboWaltz QC outputs into per-sample folder structure
    mkdir -p ${meta.id}/ribo_qc
    
    # Copy all PDF reports and summary files produced by simplified script
    for pdf in *.pdf; do
        [ -f "\$pdf" ] && cp -f "\$pdf" ${meta.id}/ribo_qc/ || true
    done
    
    for summary in *_ribowaltz_enhanced_summary.txt; do
        [ -f "\$summary" ] && cp -f "\$summary" ${meta.id}/ribo_qc/ || true
    done
    
    for offsets in *_psite_offsets.tsv; do
        [ -f "\$offsets" ] && cp -f "\$offsets" ${meta.id}/ribo_qc/ || true
    done
    
    # Ensure project directory structure
    mkdir -p ${params.project_dir}/${meta.id}
    cp -r ${meta.id}/ribo_qc ${params.project_dir}/${meta.id}/ 2>/dev/null || true
    """

}