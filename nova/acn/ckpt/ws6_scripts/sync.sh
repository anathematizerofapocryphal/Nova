#!/bin/bash
# Copy small checkpoint files from work_tsopt into nova/acn/ckpt, then commit and push ws6-barriers.
set -e
R=/home/user/Nova; A=$R/nova/acn
for d in $A/work_tsopt/*/; do d=${d%/};
  n=$(basename $d); c=$A/ckpt/$n; mkdir -p $c
  for f in ts_guess.xyz ts_last.xyz dft_nimag.txt; do [ -f $d/$f ] && cp $d/$f $c/; done
  for h in fdh_guess fdh_final; do
    [ -d $d/$h ] || continue; mkdir -p $c/$h
    find $d/$h -maxdepth 1 -name '*.npy' ! -name '*.tmp.npy' -exec cp -u {} $c/$h/ \;
  done
done
cd $R
git add -A nova/acn/ckpt nova/acn/ts HANDOFF.md 2>/dev/null || true
git add nova/acn/ts_*.log 2>/dev/null || true
git diff --cached --quiet || git commit -qm "ws6: checkpoint sync $(date -u +%H:%MZ)

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
Claude-Session: https://claude.ai/code/session_019c1vsmmKdr5yamRNL4TGso"
for i in 1 2 3 4; do git -c push.negotiate=true push -q -u origin ws6-barriers >/tmp/claude-0/s/960124325837/scratchpad/push.out 2>&1 && break; sleep $((2**i)); done; grep -iE "error|rejected" /tmp/claude-0/s/960124325837/scratchpad/push.out || true
git log --oneline -1
