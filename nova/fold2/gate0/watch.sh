#!/bin/bash
# usage: watch.sh COND ; wakes (exits) when the shell condition COND is true or after 115 min; pushes gate0 results every 25 min.
push(){ cd /home/user/nova; git add -A HANDOFF_C8.md nova/fold2/PLAN_MD.md nova/fold2/gate0 nova/fold2/gate1; git diff --cached --quiet || git commit -qm "fold2 (c8): gate 0 checkpoint $(date -u +%H:%M)

Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>
Claude-Session: https://claude.ai/code/session_019c1vskK2KeD2Rb5SoLKNrv"; for i in 1 2 3; do git -c push.negotiate=true push -q origin ws8-fold-b 2>/dev/null && return; sleep $((15*i)); done; echo "push failed $(date -u +%H:%M)"; }
end=$((SECONDS+6900)); last=$SECONDS; cd nova/fold2/gate0
until eval "$1"; do [ $SECONDS -ge $end ] && { echo "time limit"; break; }; sleep 15; [ $((SECONDS-last)) -ge 1500 ] && { ( push ); last=$SECONDS; }; done
( push ); date -u +%H:%M; cat dens_*.txt; grep -E ' min |FAILED' qm.log | tail -8; pgrep -fc 'qm.py'
