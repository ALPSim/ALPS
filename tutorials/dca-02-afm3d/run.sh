#!/bin/sh
# SPDX-License-Identifier: MIT
#
# DCA-02: antiferromagnetic transition of the half-filled 3D Hubbard model,
# U = 0.67 W (W = 12t), on the 18-site DCA cluster Kent3D-18B.
#
# Usage: sh /path/to/dca-02-afm3d/run.sh, from an empty working directory.
#
# For each temperature T (in units of W), runs NITER DCA iterations, one dca
# call per iteration with a new seed, and keeps the solver output of each
# iteration as sim_<it>.h5; then runs analyze.py. dca, ctaux and mpirun must
# be on the PATH. Environment variables:
#   NP     MPI ranks of the solver (default 12)
#   NITER  DCA iterations per temperature (default 40)
#   TLIST  temperatures in units of W (default 0.020 0.025 0.030 0.033 0.035 0.037 0.040)
# ctaux.SWEEPS is per rank; run.sh keeps 24000 sweeps in total, whatever NP.
set -e

here=$(cd "$(dirname "$0")" && pwd)
NP=${NP:-12}
NITER=${NITER:-40}
TLIST=${TLIST:-"0.020 0.025 0.030 0.033 0.035 0.037 0.040"}

for program in dca ctaux mpirun; do
  command -v "$program" >/dev/null 2>&1 || { echo "run.sh: $program is not on the PATH" >&2; exit 1; }
done
library=${DCA_CLUSTER_LIBRARY:-$(dirname "$(command -v dca)")/../share/alps/dca/cluster3d.xml}
[ -f "$library" ] || { echo "run.sh: no cluster library at $library; set DCA_CLUSTER_LIBRARY" >&2; exit 1; }

# One thread per MPI rank: multithreaded BLAS would oversubscribe the cores.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
sweeps=$((24000 / NP))

for T in $TLIST; do
  beta=$(python3 -c "print(f'{1/(12*$T):.6f}')")
  mkdir -p T$T
  sed -e "s/-np 12/-np $NP/" -e "s/^ctaux.SWEEPS = .*/ctaux.SWEEPS = $sweeps/" \
      "$here/parm_afm3d" > T$T/parm
  start=$(date +%s)
  it=0
  while [ $it -lt "$NITER" ]; do
    (cd T$T && dca parm --dca.LATTICE_LIBRARY="$library" --BETA=$beta \
        --SEED=$((it + 1)) > dca.log 2>&1 \
        && cp sim.h5 sim_$it.h5) \
        || { echo "run.sh: dca failed at T = $T W, iteration $it; see $PWD/T$T/dca.log" >&2; exit 1; }
    it=$((it + 1))
  done
  echo "T = $T W (beta t = $beta): $NITER iterations in $(( $(date +%s) - start )) s"
done

python3 "$here/analyze.py"
