#!/bin/bash
# Container 8: one watcher. Pushes hold8 checkpoints every 25 min; exits when hold8 writes ~/WAKE or stops running.
cd /home/user/nova; push(){ git add -A HANDOFF_C8.md nova/fold2/hold8* nova/fold2/solv8* nova/fold2/watch8.sh; git commit -qm "fold2 (c8): hold8 checkpoint $(date -u +%H:%M)

Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>
Claude-Session: https://claude.ai/code/session_019c1vskK2KeD2Rb5SoLKNrv"; for i in 1 2 3; do git -c push.negotiate=true push -q origin ws8-fold-b 2>/dev/null && return; sleep $((15*i)); done; echo "push failed $(date -u +%H:%M)"; }
end=$((SECONDS+6900)); last=$SECONDS
while [ ! -e ~/WAKE ] && [ $SECONDS -lt $end ]; do sleep 20; pgrep -f 'python hold8.py' >/dev/null || { [ -e ~/WAKE ] || echo "hold8 stopped without a result"; break; }; [ $((SECONDS-last)) -ge 1500 ] && { push; last=$SECONDS; }; done
push; cat ~/WAKE 2>/dev/null; tail -4 nova/fold2/hold8.log
