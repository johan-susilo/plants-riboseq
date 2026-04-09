
process TRIM_DEPLETE {
    tag { "${meta.id}" }
    publishDir "${params.project_dir}/${meta.id}/trimming", mode: 'copy'
    errorStrategy 'retry'
    maxRetries 1

    input:
    tuple val(meta), path(fastq)

    output:
    tuple val(meta), path("${meta.id}.depleted.fastq.gz"), emit: trimmed_fastq

    script:
    def adapter = (meta.adapter_3p ?: '').toString()
    // Use sample.csv RPF parameters with fallback to config defaults
    // Note: prf_len_min/prf_len_max are defined in the pipeline config as params.prf_len_min / params.prf_len_max
    def _prf_min = (params.prf_len_min != null) ? params.prf_len_min : 25
    def _prf_max = (params.prf_len_max != null) ? params.prf_len_max : 35
    def rpfMin  = (meta.rpf_min != null && meta.rpf_min != '') ? meta.rpf_min.toString() : _prf_min.toString()
    def rpfMax  = (meta.rpf_max != null && meta.rpf_max != '') ? meta.rpf_max.toString() : _prf_max.toString()
    def study   = (meta.study_type ?: '').toString()
    def extra5p = (params.extra_5p_adapters ?: '').toString()
    
    // Ensure RNA samples don't use RPF length filtering
    if (meta.assay == 'RNA') {
        rpfMin = '18'  // Minimum length for RNA
        rpfMax = ''    // No maximum for RNA
    }
    // Optional Bowtie2 index basenames; can be a list or a space-separated string
    def bowtieIdxParam = params.bowtie_indexes
    def bowtieArgs = ''
    if (bowtieIdxParam instanceof List && bowtieIdxParam.size()>0) {
        bowtieArgs = bowtieIdxParam.collect{ it.toString() }.join(' ')
    } else if (bowtieIdxParam) {
        bowtieArgs = bowtieIdxParam.toString()
    }
    def bowtie  = (params.bowtie_indexes instanceof List) ? params.bowtie_indexes.join(' ') : (params.bowtie_indexes ?: '').toString()

    """
    set -euo pipefail
    module purge || true
    module load FastQC || true
    module load fastp || true

    # Assuming 'ribotool' is active or handled via Nextflow conda directive

    export EXTRA_3P_ADAPTERS="${adapter}"
    export RPF_LEN_MIN="${rpfMin}"
    export RPF_LEN_MAX="${rpfMax}"
    export STUDY_TYPE="${study}"
    export EXTRA_5P_ADAPTERS="${extra5p}"
    export TOOL_LEN_DIST="${baseDir}/bin/check_length_distribution.py"

    ${baseDir}/bin/trim.sh \\
        ${meta.id} \\
        ${fastq} \\
        ${meta.assay} \\
        all \\
        ${task.cpus} ${bowtieArgs}

    if [ ! -f "${meta.id}.depleted.fastq.gz" ]; then
        echo "ERROR: expected ${meta.id}.depleted.fastq.gz not found"
        ls -la
        exit 1
    fi

    # move final FASTQ + folder into project_dir
    mkdir -p ${params.project_dir}/${meta.id}
    cp ${meta.id}.depleted.fastq.gz ${params.project_dir}/${meta.id}/
    cp -r ${meta.id}/trimming ${params.project_dir}/${meta.id}/ 2>/dev/null || true
    
    conda deactivate
    """
}