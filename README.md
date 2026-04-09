# Scalable Nextflow Pipeline for Integrated Ribo-Seq & RNA-Seq Analysis

A fully modularized, Nextflow pipeline designed for the integrated processing, quantification, and differential analysis of Ribosome Profiling (Ribo-seq) and bulk RNA-seq data. 

This pipeline is engineered for deployment on High-Performance Computing (HPC) environments.

## 🧬 Pipeline Architecture
The workflow is divided into independent modules to ensure scalability and reproducibility:

1. **Data Acquisition:** Automated retrieval via `prefetch` / `fasterq-dump`.
2. **Quality Control:** FastQC profiling (`rna_qc`, `ribo_qc`).
3. **Preprocessing:** Adapter trimming and rRNA/tRNA depletion (`trim_deplete`).
4. **Alignment:** Splice-aware mapping to reference genomes using STAR (`map_star`).
5. **Quantification:** Feature extraction and counting (`quantify`).
6. **Downstream Analysis:** * Principal Component Analysis (`pca`)
    * Differential Expression Analysis via DESeq2 (`differential_expression`)
7. **Reporting:** Aggregation of logs and QC metrics via MultiQC (`multiqc`, `combine_reports`).

## 📁 Repository Structure
* `main.nf`: Core pipeline orchestration script.
* `nextflow.config`: Global configuration, SLURM executor settings, and HPC resource allocation.
* `modules/`: Contains isolated DSL2 process definitions for each pipeline step.
* `bin/`: Executable scripts (R and Python) automatically added to the pipeline's `$PATH` for specialized downstream tasks (e.g., `diff_analysis.R`, `bed_to_bam.py`).
* `sample_template.csv`: Template for defining experimental metadata and fastq paths.

## 🚀 Usage
The pipeline is executed via a single command, passing the sample sheet and specifying the HPC profile:

```bash
nextflow run main.nf -profile slurm --samples sample_template.csv