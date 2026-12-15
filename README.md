This repo contains a pipeline to process raw reads obtained from an Illumina S2 cell NGS run prepared with a QIAGEN miRNA library prep kit with UMIs.

**DIRECTORIES**
- "Local" To run the pipeline locally on a BASH terminal.
- "NextFlow" To use Nextflow to run the pipeline (Locally or in a HPC).
- "SLURM" To run the pipeline using SLURM in an HPC context.
- "Reference" Run _get_reference_ to download the _human miRnome_ from miRBase or miRGeneDB and resolve duplicated sequences within the same DB or when using both.
- "Samples" Samples to be processed through the pipeline.
- "Analysis" To convert vector counts resulting from running the pipeline into a counts matrix and perform biostatistical analyses with R.
- "environment.yml" Instructions to build the micromamba environment with the necessary tools to run the pipeline.

Note: To build a micromamba environment with the tools needed to run this pipeline, run the following command on a terminal at the repository root:
micromamba create -f environment.yml
