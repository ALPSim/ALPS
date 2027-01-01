#!/bin/sh
# SPDX-License-Identifier: MIT
# Submits all stages; each waits for the ones it needs. After a stopped job, run
# it again in the same directory: complete stages end at once.
set -e
loop=$(sbatch --parsable job_loop.sh)
g4=$(sbatch --parsable --dependency=afterok:$loop job_four_point.sh)
df=$(sbatch --parsable --dependency=afterok:$g4 job_opendf.sh)
echo "loop $loop, four-point runs $g4, opendf $df"
