#!/bin/bash
# SPDX-License-Identifier: MIT
# Stage 1: converge the DMFT bath, without the four-point measurement.
#SBATCH --job-name=df-loop
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=1G
#SBATCH --time=00:30:00
#SBATCH --output=%x-%j.out
. "${SLURM_SUBMIT_DIR:-.}/settings.sh"

# Iteration i reads G0_<i>.h5 and writes G0_<i+1>.h5. G0_<i+1>.h5 gets its name
# only when the iteration is complete, so a job that was stopped continues with
# the iteration it was in. G0_0.h5 is the noninteracting bath, made by dca.
mkdir -p loop && cd loop || exit 1
i=0
while [ -s G0_$((i + 1)).h5 ]; do i=$((i + 1)); done
while [ $i -lt "$NITER" ]; do
  dca "$work/parm_dmft" --dca.LATTICE_LIBRARY="$library" --solver.SOLVER="$solver" \
      --dca.G0_OMEGA_INPUT=G0_$i.h5 --dca.G0_OMEGA_OUTPUT=G0_new.h5 --sc.MAX_IT=1 \
      --ctaux.SWEEPS=100000 --MAX_TIME=120 --SEED=$((100 + i)) > dca_$i.log 2>&1 || stop "dca failed, see loop/dca_$i.log"
  mv Greens_0.h5 Greens_it$i.h5 && mv G0_new.h5 G0_$((i + 1)).h5 || exit 1
  i=$((i + 1))
done
cp G0_$i.h5 ../bath.tmp && mv ../bath.tmp ../bath.h5
