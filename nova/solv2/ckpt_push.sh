#!/bin/bash
# Keep-awake + checkpoint pusher: every 25 min, commit results AND checkpoints (geomeTRIC trajectories, per-displacement
# gradient .npy, Hessians, SCF chkfiles; all < 50 MB) to ws2-solvents. Runs ~100 min, then exits (relaunch it).
cd /home/user/nova_repo
for i in 1 2 3 4; do
  git add nova/solv2 >/dev/null 2>&1
  git add -f nova/solv2/ts2/work_tsopt nova/solv2/work/prot2_svp >/dev/null 2>&1
  git reset -q -- $(git ls-files -c -o --exclude-standard -z nova/solv2 2>/dev/null | xargs -0 -r find 2>/dev/null -size +50M) 2>/dev/null
  git commit -qm "ws2: checkpoint push $(date -u +%H:%M)

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
Claude-Session: https://claude.ai/code/session_019c1vsmyjGExqEQdVXDeCU7" >/dev/null 2>&1
  for t in 1 2 3 4; do git push -q origin ws2-solvents 2>/dev/null && break; sleep $((t*10)); done
  echo "$(date -u +%H:%M) pushed $(git rev-parse --short HEAD)"
  [ $i -lt 4 ] && sleep 1500
done
