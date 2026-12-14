#!/bin/bash
# WS4 launcher: one single-threaded worker per core; each runs the queues in order, skipping finished tasks.
cd "$(dirname "$0")"; . /tmp/claude-0/s/494505667444/scratchpad/venv/bin/activate
N=$(nproc --all)
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; ulimit -s unlimited
mkdir -p logs
for w in $(seq 0 $((N-1))); do
  ( for q in acidswitch energy carbamate; do [ -f $q.py ] && python $q.py $w $N >> logs/${q}_$w.log 2>&1; done ) &
done
wait
