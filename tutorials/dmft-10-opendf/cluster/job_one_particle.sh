#!/bin/bash
# SPDX-License-Identifier: MIT
# Optional: G and Sigma from a run of their own, one long iteration from the same bath.
#SBATCH --job-name=df-g
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=1G
#SBATCH --time=01:00:00
#SBATCH --output=%x-%j.out
. "${SLURM_SUBMIT_DIR:-.}/settings.sh"

# No limit on the sweeps: each rank stops after MAX_TIME seconds. ctaux writes
# its results only then, so MAX_TIME must be well below --time.
one_iteration one_particle parm_dmft --ctaux.SWEEPS=1000000000 --MAX_TIME=3000 --SEED=200
