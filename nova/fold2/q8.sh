#!/bin/bash
# Container 8 queue (coordinator's budget plan, user-confirmed 15 Dec 22:40 UTC). Keeps 4 cores busy until ~Sun 20 Dec:
#   (16 Dec, after the failed positive control + diag8) 1. mPE control with the fixed sampler (ctrl8.py, run twice =
#   one retry), 2. L=12 re-screen of both families with the fixed sampler (res3/), plus one retry pass. L=20 waits for a decision.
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
    s=$(cat pipe2_c8.log ctrl8.log 2>/dev/null | grep -E ' (ok n=|[a-z]+-fail)' | tail -4 | grep -c fail)
    [ "$s" -ge 4 ] && [ ! -e ~/WAKE ] && wake "more than 3 failures in a row (see pipe2_c8.log)"
  done ) &
WD=$!
step() { C8_L=$1 python run_c8.py 4 >> pipe2_c8.log 2>&1 || wake "run_c8.py L=$1 crashed (exit $?)"; }
# 16 Dec: plan changed after the failed positive control (ws1-fold 75f07d0) and diag8: fixed sampler only.
python ctrl8.py >> ctrl8.log 2>&1; python ctrl8.py >> ctrl8.log 2>&1 || wake "ctrl8.py crashed"
wake "mPE control (fixed sampler) done: evaluate res_ctrl8 / ck8 with ctrl_an.py; L=12 re-screen continues"
C8_FIX=1 step 12; C8_FIX=1 step 12
wake "queue empty: fixed-sampler L=12 re-screen done; L=20 only if the control folded (needs a decision)"
kill $WD
