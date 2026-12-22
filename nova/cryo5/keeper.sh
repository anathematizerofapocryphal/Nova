#!/bin/bash
# The single keep-awake (Claude background task, 2-hour limit): every 15 min relaunch the queue if its workers are
# gone; every 30 min mirror the small restart files of running tasks into ckpt/ and push them (see HANDOFF.md).
# Ends by itself at ~119 min after a final push, so its end is the only wake-up.
cd "$(dirname "$0")"; REPO=$(git rev-parse --show-toplevel); T0=$SECONDS; last=-9999
push() {
  rm -rf ckpt; mkdir -p ckpt
  (cd work 2>/dev/null && find . \( -name 'seg_*' -o -name meta.json -o -name start.xyz -o -name 'frame*.json' \) \
     -size -50M -print0 | xargs -0 -r cp --parents -t ../ckpt)
  source /tmp/claude-0/s/494505667444/scratchpad/venv/bin/activate 2>/dev/null && python analyze.py > /dev/null 2>&1
  (cd "$REPO" && git add -A nova/cryo5/ckpt nova/cryo5/res nova/cryo5/run.log nova/cryo5/tables.md > /dev/null 2>&1
   git commit -qm "cryo5: checkpoints $(date -u +%H:%M)

Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>
Claude-Session: https://claude.ai/code/session_019c1vskiUDdu4UeMunVZhDH" > /dev/null 2>&1
   for t in 1 2 3 4; do git push -q origin ws5-cryo 2>/dev/null && break; sleep $((t * 15)); done)
}
while [ $((SECONDS - T0)) -lt 6900 ]; do
  bash cleantmp.sh
  pgrep -f "python run.py" > /dev/null || { echo "$(date +%H:%M) watchdog: queue not running, relaunching" >> run.log; bash launch.sh; }
  [ $((SECONDS - last)) -ge 1790 ] && { push; last=$SECONDS; }
  left=$((7080 - (SECONDS - T0))); [ $left -gt 900 ] && left=900; [ $left -gt 0 ] && sleep $left
done
push
