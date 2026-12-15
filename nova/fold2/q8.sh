#!/bin/bash
# Container 8 queue (coordinator's budget plan, user-confirmed 15 Dec 22:40 UTC). Keeps 4 cores busy until ~Sun 20 Dec:
#   1. rest of L=12 (aminoborane hexane, thiazyl_phos), then a retry pass (each failed task gets exactly one retry)
#   2. L=20 for both families at len x0.3 (len_L20.txt; see HANDOFF_C8.md for why), then a retry pass
# pipe2 saves every stage (<= ~12-20 min); pusher8.sh pushes every 25 min. Writes ~/WAKE (one line) when it needs a person:
# queue empty, more than 3 failures in a row, disk over 90%, or a driver crash.
cd /home/user/nova/nova/fold2
. /tmp/claude-0/s/494505667444/scratchpad/venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_CORETYPE=Haswell F2FAMS=aminoborane,thiazyl_phos
ulimit -s unlimited
wake() { echo "$(date -u +%d.%H:%M) $1" > ~/WAKE; echo "$(date -u +%H:%M) WAKE: $1" >> pipe2_c8.log; }
pgrep -f pusher8.sh >/dev/null || nohup ./pusher8.sh >/dev/null 2>&1 < /dev/null &
( while sleep 600; do   # watchdog: disk and failure streak
    u=$(df --output=pcent /home/user | tail -1 | tr -dc 0-9); [ "$u" -gt 90 ] && wake "disk at ${u}%"
    s=$(grep -E ' (ok n=|[a-z]+-fail)' pipe2_c8.log | tail -4 | grep -c fail)
    [ "$s" -ge 4 ] && [ ! -e ~/WAKE ] && wake "more than 3 failures in a row (see pipe2_c8.log)"
  done ) &
WD=$!
step() { C8_L=$1 python run_c8.py 4 >> pipe2_c8.log 2>&1 || wake "run_c8.py L=$1 crashed (exit $?)"; }
step 12; step 12
[ -e len_L20.txt ] || echo x0.3 > len_L20.txt
step 20; step 20
wake "queue empty: L=12 and L=20 done for aminoborane and thiazyl_phos"
kill $WD
