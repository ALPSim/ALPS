#!/bin/bash
# SPDX-License-Identifier: MIT
# DMFT-10 on a cluster with Slurm. Copy params.ini and this file to a new directory.
#
# All in one job:          sbatch job.sh
# Or one job per stage:    a=$(sbatch --parsable job.sh --stage=dmft)
#                          b=$(sbatch --parsable --dependency=afterok:$a job.sh --stage=vertex)
#                          sbatch --dependency=afterok:$b --ntasks=1 job.sh --stage=df
#
# After a job that was stopped, submit it again: complete stages and iterations are kept.
#SBATCH --job-name=opendf
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2G
#SBATCH --time=01:30:00
#SBATCH --output=%x-%j.out

# The modules ALPS was built with, and where it is installed:
# module load gcc openmpi hdf5 openblas
export PATH=/path-to-alps-installation/bin:$PATH

# Six DMFT iterations of 300 s and, with vertex_factor = 8, a four-point run of 2400 s: 70 minutes.
# ctaux writes its results only when its time is over, so --time must be longer than all stages together.
opendf_run params.ini --processes="$SLURM_NTASKS" --launcher=srun --MAX_TIME=300 "$@"
