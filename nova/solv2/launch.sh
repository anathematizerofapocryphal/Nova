#!/bin/bash
# Resumable. Limits (WORKSTREAMS s6): <=3 DFT procs total, PYSCF_MAX_MEMORY=3000, 4th core for xTB.
# Main solvolysis queue: 2 DFT workers.  prot2 calibration: xTB on core 4, then 1 DFT worker.
cd /home/user/nova/solv2
. /tmp/claude-0/s/494505667444/scratchpad/venv/bin/activate
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYSCF_MAX_MEMORY=3000; ulimit -s unlimited
python run.py xtb >> logs/xtb.log 2>&1 && rm -rf work/[0-9a-f]*
(python prot2.py xtb 1 >> logs/prot2.log 2>&1; python prot2.py dft 1 >> logs/prot2.log 2>&1) &
python dftqueue.py 2 >> logs/dft.log 2>&1
wait
python analyze.py > logs/table.txt 2>&1
