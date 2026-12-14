#!/bin/bash
# WS4 launcher (16 GB box): 3 DFT workers (PYSCF_MAX_MEMORY=3000 MB) + 1 xTB pre-optimisation worker. Resumes on rerun.
cd "$(dirname "$0")"; . /tmp/claude-0/s/494505667444/scratchpad/venv/bin/activate
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYSCF_MAX_MEMORY=3000; ulimit -s unlimited
mkdir -p logs; rm -rf proton/*.claim proton/*.pclaim eclaim
( python acidswitch.py xtb >> logs/xtb.log 2>&1; python energy.py xtb >> logs/xtb.log 2>&1 ) &
for w in 0 1 2; do
  ( for q in acidswitch energy carbamate; do [ -f $q.py ] && python $q.py $w 3 >> logs/${q}_$w.log 2>&1; done ) &
done
wait
