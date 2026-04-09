
process RNA_QC {
    tag { "RNA_QC_${meta.id}" }
    cache true
    errorStrategy 'retry'
    publishDir "${params.project_dir}/${meta.id}/ribo_qc", mode: 'copy'

    input:
    tuple val(meta), path(bam), path(gtf)

    output:
    path "*_RNA_metacoverage.pdf"

    script:
    """
    set -euo pipefail
    module purge || true
    # Ensure R 4.2.x to match installed riboWaltz/rlang
    module load R/4.2.1 || module load R-4.2.1 || module load R/4.2 || module load R || true
    # Use user's library where riboWaltz is installed
    module load samtools || true

    echo "RNA_QC: sample=${meta.id}"
    echo "RNA_QC: bam=${bam}"
    echo "RNA_QC: gtf=${gtf}"

    # Ensure BAM is indexed for Rsamtools
    if [ ! -f "${bam}.bai" ]; then
        echo "Indexing BAM for RNA_QC: ${bam}"
        samtools index ${bam}
    fi

    # Generate samtools QC for RNA BAMs and organize for MultiQC
    mkdir -p ${meta.id}/mapping_rna
    samtools flagstat ${bam} > ${meta.id}/mapping_rna/${meta.id}.rna.flagstat.txt
    samtools stats ${bam} > ${meta.id}/mapping_rna/${meta.id}.rna.samtools.stats
    mkdir -p ${params.project_dir}/${meta.id}
    cp -r ${meta.id}/mapping_rna ${params.project_dir}/${meta.id}/ 2>/dev/null || true


    Rscript ${baseDir}/bin/rna_metacoverage.R \
        --bam ${bam} \
        --gtf ${gtf} \
        --out ${meta.id}_RNA_metacoverage.pdf \
        --min_len 200

    # Basic post-run verification
    if ! ls ${meta.id}_RNA_metacoverage.pdf >/dev/null 2>&1; then
        echo "WARNING: RNA_QC did not produce ${meta.id}_RNA_metacoverage.pdf" >&2
    fi
    """
}