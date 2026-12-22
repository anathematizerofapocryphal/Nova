#!/bin/bash
exec 9>/tmp/claude-0/s/960124325837/scratchpad/sync.lock; flock -w 50 9   # one sync at a time
# Copy small checkpoint files from work_tsopt into nova/acn/ckpt, then commit and push ws6-barriers.
set -e
R=/home/user/Nova; A=$R/nova/acn
for d in $A/work_tsopt/*/; do d=${d%/};
  n=$(basename $d); c=$A/ckpt/$n; mkdir -p $c
  for f in $d/ts_*.xyz $d/dft_nimag.txt; do [ -f $f ] && cp $f $c/; done
  for h in $d/fdh_*/; do
    h=$(basename $h); [ -d $d/$h ] || continue
    case $h in *.stale*) continue;; esac
    rm -rf $c/$h; mkdir -p $c/$h
    find $d/$h -maxdepth 1 -name '*.npy' ! -name '*.tmp.npy' -exec cp {} $c/$h/ \;
  done
done
cd $R
git add -A nova/translation nova/solvolysis/data nova/acn/ckpt nova/acn/ts nova/acn/ts_opt.py nova/acn/barrier.py nova/acn/ionpair.py nova/acn/refconf.py nova/acn/ionpair2.py nova/acn/prelim.py nova/acn/tsconf.py nova/acn/adduct_dft.py HANDOFF.md 2>/dev/null || true
git add -A -- ':(glob)nova/acn/ts_*.log' 2>/dev/null || true
git diff --cached --quiet || git commit -qm "ws6: checkpoint sync $(date -u +%H:%MZ)

Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>
Claude-Session: https://claude.ai/code/session_019c1vsmmKdr5yamRNL4TGso"
for i in 1 2 3 4; do git -c push.negotiate=true push -q -u origin ws6-barriers >/tmp/claude-0/s/960124325837/scratchpad/push.out 2>&1 && break; sleep $((2**i)); done; grep -iE "error|rejected" /tmp/claude-0/s/960124325837/scratchpad/push.out || true
git log --oneline -1
