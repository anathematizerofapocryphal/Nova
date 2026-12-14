#!/bin/bash
# Run after any container restart: clears stale claims, then (re)starts keeper.sh if it is not running.
cd /home/user/nova
if ! pgrep -f keeper.sh >/dev/null; then
  if ! pgrep -f "queue.py|readout_|site_md" >/dev/null; then
    for c in foldscreen/claims/*; do k=$(basename $c); grep -qh "^$k done" foldscreen/logs/worker*.out 2>/dev/null || rmdir $c; done
    for c in inorganic/readout/claim_*; do j=${c#inorganic/readout/claim_}; [ -f inorganic/readout/$j.json ] || rmdir $c; done
  fi
  nohup ./keeper.sh > /dev/null 2>&1 &
  echo "$(date -u) restart.sh: keeper started" >> keeper.log
else echo "keeper already running"; fi
tail -2 keeper.log; ls foldscreen/claims | wc -l; grep -v '^#' foldscreen/jobsA.txt | grep -vc '^\s*$'
