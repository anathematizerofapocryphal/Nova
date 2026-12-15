#!/bin/bash
# WS3 keep-awake + checkpoint pusher (run as a background task). $1 = minutes to run (default 115).
# Every 30 min (and at exit): relaunch dead slots (run_ws3.sh resumes), force-add small checkpoints, commit, push.
END=$(( $(date +%s) + ${1:-115}*60 )); R=/home/user/nova_repo; N=$R/nova
push() {
  ( flock -w 600 9 || exit 0
    cd $R
    /home/user/nova/readout2/run_ws3.sh >/dev/null 2>&1 9>&-
    git add nova/inorganic/readout/*.json nova/readout2/out/*.json nova/readout2/cu2fix/*.json nova/readout2/cu2fix/*.npy 2>/dev/null
    find nova/inorganic/readout nova/readout2/out nova/readout2/cu2fix -path '*/w_*' \( -name '*.chk' -o -name 'stage.json' \
      -o -name 'best.json' -o -name 'hess.out' -o -name '*.npy' -o -name 'o.xtbopt.xyz' -o -name 'sp_*.json' -o -name 'rrho_*.json' \) \
      -size -50M 2>/dev/null | xargs -r git add -f
    git -c user.name="Claude" -c user.email="noreply@anthropic.com" commit -qm "WS3: checkpoint/results $(date -u +%H:%M)

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
Claude-Session: https://claude.ai/code/session_019c1vsokQNjFLkbAcZX5Q5S" >/dev/null 2>&1
    for t in 1 2 3 4; do git push -q origin ws3-readout 2>/dev/null && break; sleep $((t*15)); done
    echo "$(date -u +%H:%M) slots=$(pgrep -f 'ws3slo[t][0-9] [0-9]' | wc -l) results=$(ls $N/inorganic/readout/*.json $N/readout2/out/*.json $N/readout2/cu2fix/*.json 2>/dev/null | wc -l)"
  ) 9>/tmp/ws3push2.lock
}
while [ $(date +%s) -lt $END ]; do push; sleep 1800; done
push
