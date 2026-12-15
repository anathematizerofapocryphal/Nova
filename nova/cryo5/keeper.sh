#!/bin/bash
# Watchdog + checkpoint pusher (run as a visible background task; it also keeps the container awake).
# Every 15 min: relaunch the queue if its workers are gone. Every 30 min: mirror the small restart files of
# running tasks into ckpt/ and push them, so a fresh machine can resume (see HANDOFF.md).
cd "$(dirname "$0")"; REPO=$(git rev-parse --show-toplevel); i=0; T0=$SECONDS
# ends itself just before the 2-hour task limit, after a final checkpoint push (no stop-hook follow-up)
while true; do
  [ $((SECONDS - T0)) -gt 6200 ] && i=0
  if ! pgrep -f "python run.py" > /dev/null; then
    echo "$(date +%H:%M) watchdog: queue not running, relaunching" | tee -a run.log; bash launch.sh
  fi
  if [ $((i % 2)) -eq 0 ]; then
    rm -rf ckpt; mkdir -p ckpt
    (cd work 2>/dev/null && find . \( -name 'seg_*' -o -name meta.json -o -name start.xyz -o -name 'frame*.json' \) \
       -size -50M -print0 | xargs -0 -r cp --parents -t ../ckpt)
    cd "$REPO" && git add -A nova/cryo5/ckpt nova/cryo5/res nova/cryo5/run.log > /dev/null 2>&1
    git commit -qm "cryo5: checkpoints $(date -u +%H:%M)

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
Claude-Session: https://claude.ai/code/session_019c1vskiUDdu4UeMunVZhDH" > /dev/null 2>&1 && \
      for t in 1 2 3 4; do git push -q origin ws5-cryo 2>/dev/null && break; sleep $((t * 15)); done
    echo "$(date +%H:%M) watchdog: checkpoints pushed ($(find nova/cryo5/ckpt -type f | wc -l) files)"
    cd - > /dev/null
  fi
  [ $((SECONDS - T0)) -gt 6200 ] && exit 0
  i=$((i + 1)); sleep 900
done
