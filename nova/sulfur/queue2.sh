#!/bin/bash
# round 3 (ionic amine route): GFN2 now; DFT of the new species once queue.sh has finished. Detached, resumable.
cd /home/user/nova/nova/sulfur; . /tmp/claude-0/s/494505667444/scratchpad/venv/bin/activate; ulimit -s unlimited
export OMP_STACKSIZE=1G
(while pgrep -f "bash queue2.sh" >/dev/null; do sleep 1500; bash push.sh; done) &
echo "$(date +%H:%M) queue2 start"
if ! (python sref.py 400 > sref3_400K.log 2>&1 && python sref.py 500 > sref3_500K.log 2>&1); then echo "$(date +%H:%M) sref3 FAILED"; bash push.sh "sulfur: sref round 3 failed"; fi
python summarize.py > /dev/null 2>&1; bash push.sh "sulfur: GFN2 round 3 (ionic amine route)"; echo "$(date +%H:%M) sref3 done"
while pgrep -f "bash queue.sh" >/dev/null; do sleep 300; done
OMP_NUM_THREADS=4 python dft.py 4 >> dft.log 2>&1; echo "$(date +%H:%M) dft3 done"
(cd c5 && python analyze_s.py > /dev/null 2>&1); python summarize.py > /dev/null 2>&1; bash push.sh "sulfur: all queues finished"; echo "$(date +%H:%M) queue2 finished"
