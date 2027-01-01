#!/bin/sh
# SPDX-License-Identifier: MIT
#
# DMFT-10: dual fermions with opendf, for the half-filled Hubbard model on the
# square lattice at U/t = 2, T/t = 1/3.
#
# Usage: sh /path/to/dmft-10-opendf/run.sh, from an empty working directory.
#
# Runs the whole tutorial in the current directory, five to ten minutes on one
# core, and then analyze.py. dca, ctaux and opendf must be on the PATH.
# Environment variables:
#   NP             MPI ranks of ctaux (default 1). More ranks make it faster, not
#                  more precise: the total number of sweeps stays the same.
#   SECOND_OPTION  no leaves out the last step, with G and Sigma from a run of
#                  their own (default yes)
# The cluster library is taken from <prefix>/share/alps/dca/cluster.xml next to
# the dca on the PATH; set DCA_CLUSTER_LIBRARY to use another file.
set -e

here=$(cd "$(dirname "$0")" && pwd)
NP=${NP:-1}

stop() { echo "run.sh: $*" >&2; exit 1; }
for program in dca ctaux opendf; do
  command -v "$program" >/dev/null 2>&1 || stop "$program is not on the PATH"
done
library=${DCA_CLUSTER_LIBRARY:-$(dirname "$(command -v dca)")/../share/alps/dca/cluster.xml}
[ -f "$library" ] || stop "no cluster library at $library; set DCA_CLUSTER_LIBRARY"

# One thread per process: multithreaded BLAS would oversubscribe the cores.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1

# run_dca DIR PARAMETER_FILE SWEEPS [--NAME=value ...]: dca in DIR, which must be new
run_dca() {
  dir=$1; file=$2; sweeps=$3; shift 3
  mkdir "$dir" || stop "start from an empty directory"
  solver=ctaux; [ "$NP" -eq 1 ] || solver="mpirun -np $NP ctaux"
  start=$(date +%s)
  (cd "$dir" && dca "$here/$file" --dca.LATTICE_LIBRARY="$library" --solver.SOLVER="$solver" \
      --ctaux.SWEEPS=$((sweeps / NP)) "$@" > dca.log 2>&1) || stop "dca failed, see $dir/dca.log"
  echo "$dir: $(( $(date +%s) - start )) s"
}

# run_opendf OUTPUT [--NAME=value ...]
run_opendf() {
  out=$1; shift
  opendf --lattice=square --kpts=32 --nbosonic=5 --input=vertex/sim.h5 --output="$out" "$@" \
      > "${out%.h5}.log" 2>&1 || stop "opendf failed, see ${out%.h5}.log"
  echo "$out: finished"
}

# 1. Converge DMFT without the four-point measurement, and keep the bath.
run_dca dmft parm_dmft 200000
cp dmft/G0_out.h5 bath.h5

# 2. One iteration from this bath with the four-point measurement: all of the input of opendf.
run_dca vertex parm_four_point 1200000

# 3. Dual fermions.
run_opendf df.h5

# Second option: G and Sigma from one more iteration from the same bath, without G4.
if [ "${SECOND_OPTION:-yes}" != no ]; then
  run_dca one_particle parm_dmft 1200000 --dca.G0_OMEGA_INPUT=../bath.h5 --sc.MAX_IT=1 --SEED=22
  run_opendf df_two_runs.h5 --ctaux_one_particle=one_particle/Greens_0.h5
fi

python3 "$here/analyze.py"
