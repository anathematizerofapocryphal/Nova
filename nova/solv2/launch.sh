#!/bin/bash
# Resumable launcher for everything left in WS2 (solvolysis table is complete). <=3 DFT procs, PYSCF_MAX_MEMORY=3000.
# Every run checkpoints at least every 15 min (per-step geometries, per-displacement Hessian gradients, SCF chkfiles).
cd /home/user/nova/solv2
. /tmp/claude-0/s/494505667444/scratchpad/venv/bin/activate
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYSCF_MAX_MEMORY=3000; ulimit -s unlimited
(python prot2_reopt.py opt; python prot2_reopt.py dft; python prot2_reopt.py report) >> logs/prot2_svp.log 2>&1 &
(cd ts2 && ./run_ts.sh) &
wait
python analyze.py > logs/table.txt 2>&1
