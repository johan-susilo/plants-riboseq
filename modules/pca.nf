
process PCA {
    tag { "PCA" }
    cache true
    errorStrategy 'retry'
    publishDir "${params.project_dir}/PCA_analysis", mode: 'copy'

    input:
    path htseq_report
    path metadata

    output:
    path "*"

    script:
    def assay_select = (params.pca_assay_types_to_select ?: '').toString()
    def cluster_flag = params.pca_cluster_on_pcs ? '--performClustering' : ''
    def nGenes       = (params.pca_num_variable_genes ?: 2000).toString()
    def nClusters    = (params.pca_num_clusters ?: 3).toString()
    def method       = (params.pca_clustering_method ?: 'kmeans').toString()
    def nPCs         = (params.pca_num_pcs_for_clustering ?: 10).toString()

    """
    set -euo pipefail
    module purge || true
    module load R || true


    Rscript ${baseDir}/bin/pca.R \\
        --counts "${htseq_report}" \\
        --metadata "${metadata}" \\
        --outdir "." \\
        --prefix "PCA_from_counts" \\
        --assayTypesToSelect "${assay_select}" \\
        --numGenes ${nGenes} \\
        --numClusters ${nClusters} \\
        --clusterMethod "${method}" \\
        --numPCsForClustering ${nPCs} \\
        ${cluster_flag}
    """
}