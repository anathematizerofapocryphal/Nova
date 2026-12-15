#!/bin/bash
# resume S8 reactive MD after the container restart (s8md.py resumes from ckpt_md/*/state.json). Detached.
cd /home/user/nova/nova/sulfur; . /tmp/claude-0/s/494505667444/scratchpad/venv/bin/activate; ulimit -s unlimited
export OMP_STACKSIZE=1G MELT_PS=5; ME=$$
(while kill -0 $ME 2>/dev/null; do sleep 1500; bash push.sh; done) &
echo "$(date +%H:%M) queue4 start (MD resume)"
for i in 1 2 3 4; do OMP_NUM_THREADS=1 python s8md.py >> s8md.log 2>&1 & sleep 5; done; wait
python summarize.py > /dev/null 2>&1; bash push.sh "sulfur: S8 reactive MD screen done"; echo "$(date +%H:%M) queue4 finished"
