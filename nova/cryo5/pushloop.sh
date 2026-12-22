#!/bin/bash
# detached pusher during the pause: commit+push results every 30 min (no Claude task involved)
cd "$(dirname "$0")"
while true; do
  sleep 1800; bash cleantmp.sh
  git add -A res run.log >/dev/null 2>&1
  git commit -qm "cryo5: checkpoint (paused, detached pusher)

Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>
Claude-Session: https://claude.ai/code/session_019c1vskiUDdu4UeMunVZhDH" >/dev/null 2>&1
  for i in 1 2 3 4; do git push -q origin ws5-cryo 2>/dev/null && break; sleep $((2**i)); done
done
