#!/bin/bash
# C10 launcher for reopt2.py (DFT re-opt of the VOID readout2 species). Safe to rerun: skips running slots.
# One queue (smallest species first) consumed by NSLOT detached slots (default 4); dead slots restart up to 5 times
# and resume from out_dft/w_* checkpoints.
S=/tmp/claude-0/s/494505667444/scratchpad; D=/home/user/nova/readout2; L=$S/logs; mkdir -p $L
NSLOT=${NSLOT:-4}
ENV=". $S/venv/bin/activate; export OMP_NUM_THREADS=${OMP:-1} MKL_NUM_THREADS=${OMP:-1} PYSCF_MAX_MEMORY=3000; ulimit -s unlimited"
cd $D && [ -s queue_reopt2.txt ] || $S/venv/bin/python -c "import reopt2 as r; print('\n'.join(sorted(r.SO2+r.H2S, key=r.size)))" > queue_reopt2.txt 2>/dev/null
for i in $(seq 1 $NSLOT); do
  if pgrep -f "ws10df[t] $i\$" >/dev/null; then echo "slot $i running"; continue; fi
  setsid nohup bash -c "$ENV; cd $D; for t in 1 2 3 4 5; do python reopt2.py \$(cat queue_reopt2.txt) >> $L/ws10dft$i.log 2>&1; tail -1 $L/ws10dft$i.log | grep -q ALLDONE && break; sleep 30; done" ws10dft $i > /dev/null 2>&1 < /dev/null &
  sleep 15
done
pgrep -fa "ws10df[t] [0-9]$" | sed 's/.* ws10dft/ws10dft/'
