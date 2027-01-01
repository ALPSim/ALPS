#!/bin/bash
# SPDX-License-Identifier: MIT
# Stage 2: iterations from the converged bath with the four-point measurement. The
# tasks of the array are independent runs, which opendf averages.
#SBATCH --job-name=df-g4
#SBATCH --array=1-4
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=1G
#SBATCH --time=01:00:00
#SBATCH --output=%x-%A_%a.out
. "${SLURM_SUBMIT_DIR:-.}/settings.sh"

n=${SLURM_ARRAY_TASK_ID:-1}
one_iteration four_point_$n parm_four_point --ctaux.SWEEPS=1000000000 --MAX_TIME=3000 --SEED=$((300 + n))
