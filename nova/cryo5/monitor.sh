#!/bin/bash
# visible keep-awake: stream the queue log for 119 min, then commit and push results before the 2-hour task limit
cd "$(dirname "$0")"; timeout 7140 tail -n 0 -F run.log
cd "$(git rev-parse --show-toplevel)" && git add -A nova/cryo5/res nova/cryo5/ckpt nova/cryo5/run.log nova/cryo5/tables.md && \
  git commit -qm "cryo5: checkpoint

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
Claude-Session: https://claude.ai/code/session_019c1vskiUDdu4UeMunVZhDH" > /dev/null; git push -q origin ws5-cryo
