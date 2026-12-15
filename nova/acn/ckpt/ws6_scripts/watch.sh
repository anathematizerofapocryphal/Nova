#!/bin/bash
# Keep-awake that ends early when events.log gets a RESULT or CRASH line.
S=/tmp/claude-0/s/960124325837/scratchpad; touch $S/events.log
start=$(grep -cE "RESULT|CRASH" $S/events.log); end=$(( $(date +%s) + ${1:-7100} ))
while [ $(date +%s) -lt $end ]; do
  [ $(grep -cE "RESULT|CRASH" $S/events.log) -gt $start ] && { tail -3 $S/events.log; exit 0; }
  pgrep -f runner.sh >/dev/null || { echo "runner.sh is not running"; exit 1; }
  sleep 30
done; echo "timer done"
