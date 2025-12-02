#!/bin/bash
module load cellranger
#SBATCH --job-name 001_bcl_mkfastq
#SBATCH --cpus-per-task=24 --mem=100g --time=8:00:00


cellranger mkfastq \
--run /data/CAVD/xxxx/sequencing_run_id \
--csv /data/~/SampleSheet.csv \
--localcores=16 \
--localmem=100
