#!/bin/bash
# resume workstream-5 queue on all cores (at most 3 DFT at once, PYSCF_MAX_MEMORY=3000)
cd "$(dirname "$0")"
. /tmp/claude-0/s/494505667444/scratchpad/venv/bin/activate
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYSCF_MAX_MEMORY=3000; ulimit -s unlimited
mkdir -p work/tmp; export TMPDIR=$PWD/work/tmp; bash cleantmp.sh   # PySCF DF scratch lives here
setsid nohup python run.py $(nproc --all) >> run.log 2>&1 < /dev/null &
