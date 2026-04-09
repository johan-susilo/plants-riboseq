
process PREFETCH {
    tag { "${meta.id}" }
    cache true
    errorStrategy 'retry'
    publishDir "${params.data_dir}", mode: 'copy'

    input:
    tuple val(meta), val(sra_id)

    output:
    tuple val(meta), path("*.fastq.gz"), emit: fastq

    script:
    """
    set -euo pipefail
    module purge || true
    module load sratoolkit/3.0.7 || true

    prefetch.sh ${sra_id}
    """
}