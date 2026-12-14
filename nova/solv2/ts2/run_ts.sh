#!/bin/bash
# WS2 barriers (task 3): 3 most downhill link solvolyses (all in HF). 2 DFT procs (prot2 uses the 3rd).
cd /home/user/nova/solv2/ts2
. /tmp/claude-0/s/494505667444/scratchpad/venv/bin/activate
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYSCF_MAX_MEMORY=3000 WS2_SOLV=HF; ulimit -s unlimited
python ts_opt.py HF_PA1_shuttle HF_BN_shuttle >> ts_a.log 2>&1 &
python ts_opt.py HF_PAO_shuttle >> ts_b.log 2>&1 &
wait
