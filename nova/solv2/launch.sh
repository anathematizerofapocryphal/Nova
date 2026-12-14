#!/bin/bash
# Resumable: xtb for all species, then DFT queue (4 workers), then H2SO4 cluster protonation.
cd /home/user/nova/solv2
. /tmp/claude-0/s/494505667444/scratchpad/venv/bin/activate
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; ulimit -s unlimited
python run.py xtb >> logs/xtb.log 2>&1
python dftqueue.py $(getconf _NPROCESSORS_ONLN) >> logs/dft.log 2>&1
[ -f protonation.py ] && python protonation.py $(getconf _NPROCESSORS_ONLN) >> logs/prot.log 2>&1
python analyze.py > logs/table.txt 2>&1
