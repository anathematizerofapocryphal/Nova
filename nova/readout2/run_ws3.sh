#!/bin/bash
# WS3 launcher (resumes): clears stale claims, starts 3 DFT slots detached (PYSCF_MAX_MEMORY=3000).
# slot 1,2: inorganic/readout_all.py (readout2.py handed to container 10); slot 3: cu2fix.py then the same queue.
S=/tmp/claude-0/s/494505667444/scratchpad; N=/home/user/nova; mkdir -p $S/logs
SLOTS=${*:-1 2 3}   # optional: slots to (re)start
for d in $N/inorganic/readout $N/readout2/out $N/readout2/cu2fix $N/readout2/fe_recheck; do for c in $d/claim_*; do [ -e "$c" ] || continue
  j=${c#$d/claim_}; [ -f $d/$j.json ] || pgrep -f "ws3slo[t][0-9] [0-9]" >/dev/null || rmdir "$c"; done; done
ENV=". $S/venv/bin/activate; export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYSCF_MAX_MEMORY=3000; ulimit -s unlimited"
Q="cd $N/inorganic && python readout_all.py >> $S/logs/slot\$1.log 2>&1; cd $N/readout2 && python fe_recheck.py >> $S/logs/slot\$1.log 2>&1"
for i in $SLOTS; do
  if pgrep -f "ws3slo[t]$i $i" >/dev/null; then echo "slot $i running"; continue; fi
  PRE="cd $N/readout2 && python cu2fix.py >> $S/logs/slot$i.log 2>&1; python fe_recheck.py >> $S/logs/slot$i.log 2>&1;"   # 22 Dec: every slot takes cu2fix jobs first (claims)
  setsid nohup bash -c "$ENV; $PRE $Q" ws3slot$i $i > /dev/null 2>&1 < /dev/null 9>&- &
done
sleep 2; pgrep -fa ws3slot | cut -c1-40
