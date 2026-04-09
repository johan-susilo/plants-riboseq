
process MAP_STAR {
    tag { "${meta.id}" }
    publishDir "${params.project_dir}/${meta.id}/${meta.assay == 'RNA' ? 'mapping_rna' : 'mapping'}", mode: 'copy'

    input:
    tuple val(meta), path(trimmed_fastq)

    output:
    tuple val(meta), path("${meta.id}.bam"), emit: bam
    path "${meta.id}.tx.bam", optional: true, emit: tx_bam
    path "${meta.id}.STAR.Log.final.out", optional: true
    path "${meta.id}.STAR.mapping_summary.txt", optional: true

    script:
    def starIndex = params.ref_star_index
    def gtf = params.ref_gtf

    """
    set -euo pipefail
    module purge || true
    module load STAR || true
    module load samtools || true

        if [ ! -f "${baseDir}/bin/map.sh" ]; then
      echo "ERROR: ${baseDir}/bin/map.sh not found"; ls -la "${baseDir}/bin" || true; exit 127;
    fi
        # Validate references before mapping
    if [ ! -d "${starIndex}" ]; then echo "ERROR: STAR index folder not found: ${starIndex}"; exit 2; fi
    if [ ! -s "${gtf}" ]; then echo "ERROR: GTF file not found/empty: ${gtf}"; exit 2; fi
bash "${baseDir}/bin/map.sh" \
        ${meta.id} \
        ${trimmed_fastq} \
        ${meta.assay} \
        ${task.cpus} \
        ${starIndex} \
        ${gtf}

    # map.sh now writes canonical outputs directly into the workdir root
    # provide a short listing for easier debugging in case files are missing
    echo "MAP_STAR: workdir listing after map.sh:" >&2
    ls -la || true
    """
}