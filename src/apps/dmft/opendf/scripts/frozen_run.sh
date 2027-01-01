#!/bin/sh
# SPDX-License-Identifier: MIT
# frozen_run.sh BATHDIR RUNDIR: one dca iteration from the frozen bath, with RUNDIR/job.ini
stop() { echo "frozen_run.sh: $*" >&2; exit 1; }
[ $# = 2 ] || stop "usage: frozen_run.sh BATHDIR RUNDIR"
bath=$(cd "$1" && pwd) || stop "no directory $1"
check() { (cd "$bath" && [ -r G0.h5 ] && grep -q ' G0.h5$' SHA256SUMS && grep -q ' common.ini$' SHA256SUMS &&
           sha256sum -c --quiet SHA256SUMS) || stop "$bath does not hold the frozen bath"; }
check
cd "$2" || stop "no directory $2"
if ls | grep -qvx job.ini; then stop "$2 may contain only job.ini; use a new directory"; fi
if grep -Eq '^[[:space:]]*(BETA|MU|U|t|tprime|dca\..*|sc\..*)[[:space:]]*=' job.ini; then stop "$2/job.ini changes the physics or the bath"; fi
cat "$bath/common.ini" job.ini > p.ini || stop "cannot write $2/p.ini"
dca p.ini --dca.G0_OMEGA_INPUT="$bath/G0.h5" --dca.G0_OMEGA_OUTPUT=G0_next.h5 --sc.MAX_IT=1 > log 2>&1 ||
  stop "dca failed, see $2/log"
if grep -q "Input file could not be found" log || [ -e G0_omega_input.dat ]; then stop "dca did not read the bath"; fi
grep -q "^dca stopped after sc.MAX_IT=1 " log && [ -s sim.h5 ] && [ -s Greens_0.h5 ] || stop "incomplete run in $2"
check
