#!/bin/bash
# ws9 Task 2 queue (detached, resumable: every step skips finished work). Launch: nohup bash queue.sh >> queue.log 2>&1 &
cd /home/user/nova/nova/sulfur; . /tmp/claude-0/s/494505667444/scratchpad/venv/bin/activate; ulimit -s unlimited
export OMP_STACKSIZE=1G
echo "$(date +%H:%M) queue start"
if ! (python sref.py 400 > sref_400K.log 2>&1 && python sref.py 500 > sref_500K.log 2>&1); then echo "$(date +%H:%M) sref FAILED"; bash push.sh "sulfur: sref failed"; exit 1; fi; echo "$(date +%H:%M) sref done"
bash push.sh "sulfur: GFN2 sref round 2"
(cd c5 && OMP_NUM_THREADS=1 python run_s.py 2 >> run_s.log 2>&1; python analyze_s.py > /dev/null 2>&1; echo "$(date +%H:%M) coh done") &
OMP_NUM_THREADS=2 python dft.py 2 >> dft.log 2>&1; echo "$(date +%H:%M) dft done"
wait; python summarize.py > /dev/null 2>&1; bash push.sh "sulfur: queue finished"; echo "$(date +%H:%M) queue finished"
