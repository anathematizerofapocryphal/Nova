#!/bin/bash
# Resumable. Limits (WORKSTREAMS s6): <=3 DFT procs, PYSCF_MAX_MEMORY=3000, 4th core for xTB.
cd /home/user/nova/solv2
. /tmp/claude-0/s/494505667444/scratchpad/venv/bin/activate
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYSCF_MAX_MEMORY=3000; ulimit -s unlimited
python run.py xtb >> logs/xtb.log 2>&1 && rm -rf work/[0-9a-f]*
python protonation.py 1 xtbonly >> logs/prot.log 2>&1 &
python dftqueue.py 3 >> logs/dft.log 2>&1
wait
python protonation.py 3 >> logs/prot.log 2>&1
python analyze.py > logs/table.txt 2>&1
