#!/bin/sh
# SPDX-License-Identifier: MIT
#
# DCA-01: CT-AUX on the 2x2 DCA cluster, reproducing Figs. 2, 3 and 5 of
# Gull, Werner, Parcollet and Troyer, EPL 82, 57003 (2008).
#
# Usage: sh /path/to/dca-01-ctaux/run.sh, from an empty working directory.
#
# Runs the three parts of the tutorial in the current directory, about three
# minutes on one core, and then analyze.py. dca and ctaux must be on the PATH.
# The cluster library is taken from <prefix>/share/alps/dca/cluster.xml next to
# the dca on the PATH; set DCA_CLUSTER_LIBRARY to use another file. It is
# passed on the command line, which overrides the placeholder path in the
# parameter files, for dca and for the ctaux it starts.
set -e

here=$(cd "$(dirname "$0")" && pwd)

for program in dca ctaux; do
  command -v "$program" >/dev/null 2>&1 || { echo "run.sh: $program is not on the PATH" >&2; exit 1; }
done
library=${DCA_CLUSTER_LIBRARY:-$(dirname "$(command -v dca)")/../share/alps/dca/cluster.xml}
[ -f "$library" ] || { echo "run.sh: no cluster library at $library; set DCA_CLUSTER_LIBRARY" >&2; exit 1; }
lib="--dca.LATTICE_LIBRARY=$library"

# Part 1 (Fig. 2): eight DCA iterations with MU adjusted to density 0.9.
mkdir -p fig2
(cd fig2 && dca "$here/parm_fig2" "$lib" > dca.log)

# Part 2 (Fig. 3): the expansion order at six temperatures, then (inset of
# Fig. 1) one solver call for each K, starting from the bath at BETA = 16.
for b in 4 8 16 24 32 40; do
  mkdir -p fig3/beta$b
  (cd fig3/beta$b && dca "$here/parm_fig3" "$lib" --BETA=$b > dca.log)
done
for K in 1 5 10 20 40; do
  mkdir -p fig3/K$K
  (cd fig3/K$K && dca "$here/parm_fig3" "$lib" --BETA=16 --ctaux.K=$K --sc.MAX_IT=1 \
      --dca.G0_OMEGA_INPUT=../beta16/G0_converged.h5 > dca.log)
done

# Part 3 (Fig. 5): the frustrated plaquette, t'/t = 0.9, at half filling, for
# five values of U. The paper does not state the filling; density 1 reproduces
# its signs, MU = 0 gives higher ones. Three iterations are enough because MU
# starts close to its final value (U:MU).
for run in 3:0.80 4:0.72 5:0.62 6:0.50 7:0.35; do
  U=${run%:*}
  mkdir -p fig5/U$U
  (cd fig5/U$U && dca "$here/parm_fig5" "$lib" --U=$U --MU=${run#*:} > dca.log)
done

python3 "$here/analyze.py"
