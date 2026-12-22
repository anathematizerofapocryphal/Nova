#!/bin/bash
# keep-awake + checkpoint pusher: every 30 min commit results and small checkpoints (<50 MB) to ws4-switch
cd /home/user/nova_repo
while true; do
  git ls-files -v nova/switch2 | grep '^S ' | cut -c3- | xargs -r git update-index --no-skip-worktree
  git add -A nova/switch2 >/dev/null 2>&1
  git add -f nova/switch2/proton/*.json >/dev/null 2>&1
  find nova/switch2/tsopt/work_tsopt -type f \( -name "*.npy" -o -name "*.xyz" -o -name "*.txt" -o -name "*.json" \) -size -50M -print0 2>/dev/null | xargs -0 -r git add -f >/dev/null 2>&1
  find nova/switch2/chk nova/switch2/proton -type f \( -name '*.chk' -o -name '*.part.json' -o -name 'res.json' -o -name 's0.xyz' -o -name 'o.xtbopt.log' -o -name '*.prep.json' \) -size -50M -print0 2>/dev/null | xargs -0 -r git add -f
  git -c user.name="Claude" -c user.email="noreply@anthropic.com" commit -qm "WS4: results + checkpoints $(date -u +%H:%M)

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
Claude-Session: https://claude.ai/code/session_019c1vsox2cwV3eEQEiUjGXT" >/dev/null 2>&1 && \
  for i in 1 2 3 4; do git -c push.negotiate=true push -q origin ws4-switch >/dev/null 2>&1 && break || sleep $((i*10)); done
  # hide checkpoint churn between pushes (they change every SCF iteration)
  git ls-files nova/switch2/chk nova/switch2/proton | grep -E '\.chk$|\.part\.json$|/res\.json$|/o\.xtbopt\.log$' | xargs -r git update-index --skip-worktree
  echo "$(date -u +%H:%M) pushed $(git log -1 --format=%h) load $(cut -d' ' -f1 /proc/loadavg) done $(ls nova/switch2/proton | grep -v prep | grep -c 'json$')"
  sleep 1800
done
