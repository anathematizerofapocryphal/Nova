#!/bin/bash
# every 20 min: copy melt results + restart files (small) to branch ws0-melt and push
for i in $(seq 1 6); do
  D=/home/user/nova_melt/nova/melt; mkdir -p $D
  cd /home/user/nova/melt; cp melt.py run_melt.sh sol_*.xyz melt.log $D/ 2>/dev/null; cp -r res $D/ 2>/dev/null
  for w in work/*; do [ -d "$w" ] && mkdir -p $D/$w && cp $w/state.json $w/start.xyz $w/last.xyz $w/mdrestart $D/$w/ 2>/dev/null; done
  cd /home/user/nova_melt && git add -A nova/melt && git commit -qm "ws0 melt checkpoint $(date -u +%H:%M)" >/dev/null 2>&1
  for r in 1 2 3; do git push -q -u origin ws0-melt >/dev/null 2>&1 && break; sleep $((r*10)); done
  echo "$(date -u +%H:%M) $(grep -c '^DONE' /home/user/nova/melt/melt.log) melt jobs done; $(tail -1 /home/user/nova/melt/melt.log)"
  sleep 1200
done
