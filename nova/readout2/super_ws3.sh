#!/bin/bash
# Detached supervisor: every 30 min restart dead slots (resume = retry), push results+checkpoints,
# write ~/WAKE on disk >90%, queue empty, or 3 cycles in a row with dead slots and no new result.
R=/home/user/nova_repo; N=$R/nova; stall=0
while [ ! -e ~/WAKE ]; do
  n0=$(ls $N/inorganic/readout/*.json $N/readout2/cu2fix/*.json $N/readout2/fe_recheck/*.json 2>/dev/null | wc -l)
  alive=$(pgrep -fc "ws3slo[t][0-9] [0-9]")
  ( flock -w 600 9 || exit 0
    bash $N/readout2/run_ws3.sh >/dev/null 2>&1 9>&-
    cd $R; git add $N/inorganic/readout/*.json $N/readout2/cu2fix/*.json $N/readout2/cu2fix/*.npy $(ls $N/readout2/fe_recheck/*.json 2>/dev/null) 2>/dev/null
    find $N/inorganic/readout/w_* $N/readout2/cu2fix/w_* $N/readout2/fe_recheck/w_* -type f \( -name '*.chk' -o -name stage.json -o -name best.json -o -name hess.out -o -name '*.npy' -o -name o.xtbopt.xyz -o -name 'sp_*.json' -o -name 'rrho_*.json' \) -size -50M 2>/dev/null | xargs -r git add -f
    git add -u; git -c user.name=Claude -c user.email=noreply@anthropic.com commit -qm "WS3: checkpoint/results $(date -u +%H:%M)

Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>
Claude-Session: https://claude.ai/code/session_019c1vsokQNjFLkbAcZX5Q5S" >/dev/null 2>&1
    for i in 1 2 3 4; do git push -q origin ws3-readout 2>/dev/null && break; sleep $((2**i)); done ) 9>/tmp/ws3push2.lock
  sleep 60; now=$(pgrep -fc "ws3slo[t][0-9] [0-9]")
  [ "$(df --output=pcent /home/user | tail -1 | tr -dc 0-9)" -gt 90 ] && echo "disk over 90%" > ~/WAKE
  [ "$now" -eq 0 ] && echo "queue empty: no worker left after relaunch" > ~/WAKE
  if [ "$alive" -lt 3 ] && [ "$n0" -eq "${last:--1}" ]; then stall=$((stall+1)); else stall=0; fi; last=$n0
  [ $stall -ge 3 ] && echo "3 cycles of dead workers with no new result" > ~/WAKE
  sleep 1740
done
