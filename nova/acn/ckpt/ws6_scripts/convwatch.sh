#!/bin/bash
# wake once whenever a TS search newly converges (before its long final Hessian), listing it; known ones are in conv.seen
W=/home/user/nova/acn/work_tsopt; S=/tmp/claude-0/s/960124325837/scratchpad; touch $S/conv.seen
while true; do for f in $W/*/ts_conv.xyz; do [ -f "$f" ] && ! grep -qxF "$f" $S/conv.seen && { echo "$f" >> $S/conv.seen; echo "TS search converged: $f (check it before the final Hessian)" > ~/WAKE; }; done; sleep 60; done
