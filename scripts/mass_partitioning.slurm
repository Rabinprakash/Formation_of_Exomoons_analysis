#!/bin/bash
#SBATCH --job-name=temporal_mass
#SBATCH --partition=compute
#SBATCH --array=0-7
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --output=logs/temporal_mass_%A_%a.out
#SBATCH --error=logs/temporal_mass_%A_%a.err

cd "${SLURM_SUBMIT_DIR:-$PWD}"

RUNS=(LR40 LR46 LR52 LR56 LR60 LR65 LR70 HR65)

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

python3 -u scripts/temporal_partitioning.py \
    "${RUNS[$SLURM_ARRAY_TASK_ID]}"
