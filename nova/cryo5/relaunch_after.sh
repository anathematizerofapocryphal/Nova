#!/bin/bash
# wait for the old runner to drain, then drop placeholders and failed MD, relaunch with the fixed run.py
cd "$(dirname "$0")"
while kill -0 1854 2>/dev/null; do sleep 60; done
xargs -r rm -f < placeholders.txt; rm -f placeholders.txt res/md_*.err; rm -rf work/md_*
echo "$(date +%H:%M) relaunch after shake/topology fix" >> run.log
bash launch.sh
