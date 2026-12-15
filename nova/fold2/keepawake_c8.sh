#!/bin/bash
# Container 8 keep-awake: sleep, then commit and push results so the stop hook stays quiet. usage: keepawake_c8.sh [seconds]
sleep "${1:-7140}"
cd /home/user/nova && git add nova/fold2/ck nova/fold2/res2 nova/fold2/pipe2_c8.log HANDOFF_C8.md 2>/dev/null
git commit -qm "fold2 (c8): checkpoint $(date -u +%H:%M)

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
Claude-Session: https://claude.ai/code/session_019c1vskK2KeD2Rb5SoLKNrv" >/dev/null 2>&1
git -c push.negotiate=true push -q origin ws8-fold-b >/dev/null 2>&1 || { sleep 20; git -c push.negotiate=true push -q origin ws8-fold-b >/dev/null 2>&1; }
echo "$(date -u +%H:%M) c8 results: $(ls nova/fold2/res2 | grep -cE '^(aminoborane|thiazyl_phos)')/64  runner procs: $(pgrep -fc run12_c8.py)"
