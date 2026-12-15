#!/bin/bash
# Pushes pipe2 checkpoints (ck/), results (res2/) and the log to ws1-fold every 30 min (session-loss insurance).
cd /home/user/nova_repo
while true; do
  sleep 1800
  git add nova/fold2/ck nova/fold2/res2 nova/fold2/pipe2.log nova/fold2/len_L20.txt 2>/dev/null
  git commit -qm "fold2: checkpoint $(date -u +%H:%M)

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
Claude-Session: https://claude.ai/code/session_019c1vsmzjHfqFmGzqTc8KAg" >/dev/null 2>&1
  for i in 1 2 3; do git push -q origin ws1-fold >/dev/null 2>&1 && break; sleep 30; done
done
