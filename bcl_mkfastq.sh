#!/bin/bash
module load cellranger
#SBATCH --job-name run_0025_mkfastq_70
#SBATCH --cpus-per-task=24 --mem=100g --time=8:00:00


cellranger mkfastq \
--run /data/CAVD/internal/run0025/230920_VH00497_70_AAC7T2FHV \
--csv /data/wuw5/G002_run0025/SampleSheet.csv \
--localcores=16 \
--localmem=100
