#!/bin/bash
# C10 launcher for readout2.py (H2S/SO2/HF; handed over by C3 at 6debbc1). Safe to rerun: skips running slots.
# NSLOT detached slots (default 4, PYSCF_MAX_MEMORY=3000 each) run queue_ws10.txt (largest first). A slot that dies
# restarts up to 5 times; claims held by dead PIDs are taken over and resume from the w_* checkpoints.
S=/tmp/claude-0/s/494505667444/scratchpad; D=/home/user/nova/readout2; L=$S/logs; mkdir -p $L
NSLOT=${NSLOT:-4}
ENV=". $S/venv/bin/activate; export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYSCF_MAX_MEMORY=3000; ulimit -s unlimited"
cd $D && [ -s queue_ws10.txt ] || $S/venv/bin/python order_ws10.py > queue_ws10.txt
for i in $(seq 1 $NSLOT); do
  if pgrep -f "ws10slo[t] $i\$" >/dev/null; then echo "slot $i running"; continue; fi
  setsid nohup bash -c "$ENV; cd $D; for t in 1 2 3 4 5; do python readout2.py \$(cat queue_ws10.txt) >> $L/ws10slot$i.log 2>&1; tail -1 $L/ws10slot$i.log | grep -q ALLDONE && break; sleep 30; done" ws10slot $i > /dev/null 2>&1 < /dev/null &
  sleep 15
done
pgrep -fa "ws10slo[t] [0-9]$" | sed 's/.* ws10slot/ws10slot/'
