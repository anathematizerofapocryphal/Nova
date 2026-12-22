#!/bin/bash
# commit + push ws9 results (safe to run any time; retries network errors)
cd /home/user/nova && git add nova/sulfur HANDOFF_C9.md 2>/dev/null; git commit -qm "${1:-ws9 checkpoint $(date +%H:%M)}" -m "Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>
Claude-Session: https://claude.ai/code/session_019c1vskEJZBJhxUbSzetYVr" >/dev/null 2>&1
for i in 1 2 3 4; do git -c push.negotiate=true push -q origin ws9-sulfur 2>/dev/null && exit 0; sleep $((2**i)); done; echo "push failed $(date +%H:%M)"
