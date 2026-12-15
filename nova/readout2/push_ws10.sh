#!/bin/bash
# C10 checkpoint pusher. `push_ws10.sh loop` (run detached): push every 15 min until all slots have exited, then a
# final push.  `push_ws10.sh once`: one push.  Stages only readout2/out results + checkpoints (and tracked deletions of
# finished w_* dirs); pushes ws10-readout-b; live checkpoints go to ws10-ckpt.  One-line status in $S/ws10_status.
S=/tmp/claude-0/s/494505667444/scratchpad; R=/home/user/nova; D=$R/nova/readout2; L=$S/logs
slots() { pgrep -f 'ws10(slo[t]|df[t]) [0-9]$' | wc -l; }
push() {
  ( flock -w 600 9 || exit 0
    cd $R
    git add nova/readout2/out/*.json nova/readout2/out_dft/*.json 2>/dev/null
    # live checkpoints go to a snapshot branch (ws10-ckpt, force-pushed, parent = HEAD) through a separate index, so
    # the work branch only holds finished results and stays clean while jobs run (15 Dec 12:50)
    ( export GIT_INDEX_FILE=$S/ckpt.idx; git read-tree HEAD
      find nova/readout2/out nova/readout2/out_dft -path '*/w_*' \( -name '*.chk' -o -name 'stage.json' -o -name 'best.json' \
        -o -name 'hess.out' -o -name 'o*.xtbopt.xyz' -o -name 'opt_*.npy' -o -name 'opt_*.json' -o -name 'rrho.json' \) \
        -size -50M 2>/dev/null | xargs -r git add -f
      c=$(git -c user.name="Claude" -c user.email="noreply@anthropic.com" commit-tree $(git write-tree) -p HEAD -m "WS10 checkpoint snapshot $(date -u +%H:%M)")
      for t in 1 2 3; do git -c push.negotiate=true push -qf origin $c:refs/heads/ws10-ckpt >/dev/null 2>&1 && break; sleep 10; done )
    git -c user.name="Claude" -c user.email="noreply@anthropic.com" commit -qm "WS10: readout2 checkpoint/results $(date -u +%H:%M)

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
Claude-Session: https://claude.ai/code/session_019c1vsja6QDXb3BE6MWUieU" >/dev/null 2>&1
    ok=fail; for t in 1 2 3 4; do git -c push.negotiate=true push -q origin ws10-readout-b >/dev/null 2>&1 && { ok=ok; break; }; sleep $((t*15)); done
    n=0; for j in $(cat $D/queue_ws10.txt); do [ -f $D/out/${j//:/_}.json ] && n=$((n+1)); done
    nd=0; [ -f $D/queue_reopt2.txt ] && for j in $(cat $D/queue_reopt2.txt); do [ -f $D/out_dft/${j//:/_}.json ] && nd=$((nd+1)); done
    f=$(cat $L/ws10slot*.log $L/ws10dft*.log 2>/dev/null | grep FAILED | cut -d: -f1-4 | sort -u | tr '\n' ' ')
    echo "$(date -u +%H:%M) slots=$(slots) done=$n/$(wc -l < $D/queue_ws10.txt) dft=$nd/$(cat $D/queue_reopt2.txt 2>/dev/null | wc -l) push=$ok failed=[${f% }]" > $S/ws10_status
  ) 9>/tmp/ws10push.lock
}
if [ "$1" = loop ]; then while [ $(slots) -gt 0 ]; do sleep 900; push; done; push; else push; fi
cat $S/ws10_status
