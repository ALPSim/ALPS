# SPDX-License-Identifier: MIT
# Read by all jobs. Edit this file for your cluster.

# The modules ALPS was built with, for example:
# module load gcc openmpi hdf5 openblas
prefix=/path-to-alps-installation
export PATH=$prefix/bin:$PATH
library=$prefix/share/alps/dca/cluster.xml

# How to start an MPI program on the cores of a job: srun or mpirun, as your cluster wants it.
mpi=srun
solver="$mpi ctaux"

NITER=10                 # DMFT iterations

# One thread per MPI rank.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

stop() { echo "$0: $*" >&2; exit 1; }
cd "${SLURM_SUBMIT_DIR:-.}" || exit 1
work=$PWD
for program in dca ctaux opendf; do
  command -v $program > /dev/null || stop "$program is not on the PATH, see settings.sh"
done
[ -f "$library" ] || stop "no cluster library at $library, see settings.sh"

# one_iteration DIR PARAMETER_FILE [--NAME=value ...]: one dca iteration from bath.h5.
# DIR appears only when the iteration is complete; a second call then does nothing.
one_iteration() {
  dir=$1; file=$work/$2; shift 2
  [ ! -d "$dir" ] || { echo "$dir is complete"; return 0; }
  # Without this file dca would start from U = 0, with a warning only.
  [ -s "$work/bath.h5" ] || stop "no bath.h5: run job_loop.sh first"
  rm -rf "$dir.partial" && mkdir "$dir.partial" && cd "$dir.partial" || exit 1
  dca "$file" --dca.LATTICE_LIBRARY="$library" --solver.SOLVER="$solver" \
      --dca.G0_OMEGA_INPUT="$work/bath.h5" --sc.MAX_IT=1 "$@" > dca.log 2>&1 || stop "dca failed, see $dir.partial/dca.log"
  ! grep -q "Input file could not be found" dca.log || stop "dca did not find bath.h5"
  cd "$work" && mv "$dir.partial" "$dir"
}
