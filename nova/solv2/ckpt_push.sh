#!/bin/bash
# Keep-awake + checkpoint pusher: every 25 min, commit results AND checkpoints (geomeTRIC trajectories, per-displacement
# gradient .npy, Hessians, SCF chkfiles; all < 50 MB) to ws2-solvents. Runs ~100 min, then exits (relaunch it).
cd /home/user/nova_repo
for i in 1 2 3 4; do
  git add nova/solv2 >/dev/null 2>&1
  # snapshot live checkpoints (untracked work dirs) into the tracked mirror nova/solv2/ckpt/
  mkdir -p nova/solv2/ckpt/ts2_work_tsopt nova/solv2/ckpt/work_prot2_svp
  cp -a nova/solv2/ts2/work_tsopt/. nova/solv2/ckpt/ts2_work_tsopt/ 2>/dev/null
  cp -a nova/solv2/work/prot2_svp/. nova/solv2/ckpt/work_prot2_svp/ 2>/dev/null
  git add -f nova/solv2/ckpt >/dev/null 2>&1
  find nova/solv2 -type f -size +50M -exec git reset -q -- {} + 2>/dev/null
  git commit -qm "ws2: checkpoint push $(date -u +%H:%M)

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
Claude-Session: https://claude.ai/code/session_019c1vsmyjGExqEQdVXDeCU7" >/dev/null 2>&1
  for t in 1 2 3 4; do git push -q origin ws2-solvents 2>/dev/null && break; sleep $((t*10)); done
  echo "$(date -u +%H:%M) pushed $(git rev-parse --short HEAD)"
  [ $i -lt 4 ] && sleep 1500
done
exit 0
