#!/bin/bash
# SPDX-License-Identifier: MIT
# Stage 3: opendf. One core is enough here. For fine k-meshes or many frequencies
# use more, with ALPS built with MPI: each process needs the whole memory.
# Usage: job_opendf.sh [RESULT] [--NAME=value ...]; RESULT is df.h5 by default.
#SBATCH --job-name=df
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2G
#SBATCH --time=00:30:00
#SBATCH --output=%x-%j.out
. "${SLURM_SUBMIT_DIR:-.}/settings.sh"

out=${1:-df.h5}; shift
# All complete four-point runs, as a list.
sims=
for dir in four_point_*[0-9]; do
  [ -d "$dir" ] || stop "no complete four-point run"
  sims=$sims,$dir/sim.h5
done
echo "four-point runs: ${sims#,}"
$mpi opendf --lattice=square --kpts=32 --nbosonic=5 --input="${sims#,}" --output="$out" "$@"
