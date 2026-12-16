#!/bin/bash
# Container 8: pushes pipe2 checkpoints (ck/), results (res2/) and its log to ws8-fold-b every 25 min.
cd /home/user/nova
while true; do
  sleep 1500
  for f in nova/fold2/ck nova/fold2/res2 nova/fold2/pipe2_c8.log nova/fold2/len_L20.txt nova/fold2/c8_fails.json nova/fold2/c8_fails3.json nova/fold2/ck3 nova/fold2/ck8 nova/fold2/res3 nova/fold2/res_ctrl8 nova/fold2/ctrl8.log nova/fold2/helix8.json nova/fold2/helix8_md.log nova/fold2/fold8.json nova/fold2/fold8_summary.txt nova/fold2/fold8.log nova/fold2/RESULTS.md nova/fold2/rrho8.json nova/fold2/local8.json HANDOFF_C8.md; do [ -e "$f" ] && git add -A "$f"; done   # only existing paths: one missing path makes git add add nothing
  git commit -qm "fold2 (c8): checkpoint $(date -u +%H:%M)

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
Claude-Session: https://claude.ai/code/session_019c1vskK2KeD2Rb5SoLKNrv" >/dev/null 2>&1
  for i in 1 2 3 4; do git -c push.negotiate=true push -q origin ws8-fold-b >/dev/null 2>&1 && { date -u +%H:%M > /tmp/c8_lastpush; break; }; sleep $((15*i)); done
done
