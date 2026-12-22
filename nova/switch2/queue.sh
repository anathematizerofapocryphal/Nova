#!/bin/bash
# WS4 queue until the token reset (Sun 20 Dec 12:00 UTC): 3 DFT slots (WORKSTREAMS.md section 6) run the TS jobs of
# tsopt/tsrun.py in order of value. A failed job is retried once, then skipped and logged. A slot with no job left runs
# ONE Hessian helper for the unfinished jobs. Checkpoints: ts_opt saves every gradient/TS step (<5 min); push_ckpt.sh
# pushes every 30 min (restarted here if dead). ~/WAKE gets a one-line reason on: queue empty, >3 failures in a row, disk >90%.
cd "$(dirname "$0")"; mkdir -p logs qclaim
. /tmp/claude-0/s/494505667444/scratchpad/venv/bin/activate
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYSCF_MAX_MEMORY=3000; ulimit -s unlimited
JOBS="IM2_NH3_shuttle PP3_NH3_shuttle IM2_NH3_shuttle2 PP3_NH3_shuttle2 IM2_MeNH2_shuttle PP3_MeNH2_shuttle SS1_MeSH_shuttle C1_MeNH2_CO2_amine IM4_MeNH2_shuttle PP4_MeNH2_shuttle C1_MeNH2_NH3_shuttle IM2_MeNH2_direct"
rm -rf qclaim/*; echo 0 > logs/failstreak
wake() { echo "$(date -u +%d.%H:%M) $1" > ~/WAKE; }
guard() { while sleep 300; do
  pgrep -f push_ckpt.sh >/dev/null || (setsid nohup ./push_ckpt.sh >> logs/push.log 2>&1 &)
  [ "$(df --output=pcent / | tail -1 | tr -dc 0-9)" -gt 90 ] && wake "disk over 90%"
  [ "$(cat logs/failstreak)" -gt 3 ] && wake "more than 3 failed TS jobs in a row (logs/queue.log)"
done; }
guard & GP=$!
slot() { for n in $JOBS; do
    [ -f tsopt/ts/$n.json ] && continue; mkdir qclaim/$n 2>/dev/null || continue
    for try in 1 2; do (cd tsopt && python tsrun.py $n) >> logs/ts_$n.log 2>&1 && [ -f tsopt/ts/$n.json ] && break; done
    if [ -f tsopt/ts/$n.json ]; then echo 0 > logs/failstreak; echo "$(date -u +%d.%H:%M) done $n" >> logs/queue.log
    else echo $(( $(cat logs/failstreak) + 1 )) > logs/failstreak; echo "$(date -u +%d.%H:%M) FAILED twice, skipped $n" >> logs/queue.log; fi
  done
  if mkdir qclaim/helper 2>/dev/null; then
    left=$(for n in $JOBS; do [ -f tsopt/ts/$n.json ] || echo $n; done)
    [ -n "$left" ] && (cd tsopt && python hesshelp.py $left) >> logs/hesshelp.log 2>&1
  fi; }
for s in 1 2 3; do slot & sleep 20; done
wait $(jobs -p | grep -v "^$GP$")
kill $GP; echo "$(date -u +%d.%H:%M) queue finished" >> logs/queue.log; wake "queue empty: all TS jobs done or skipped (logs/queue.log)"
