#!/bin/bash
# round 3b: resample amine/S8 clusters -> GFN2 thermo -> DFT of resampled species -> explicit S8 reactive MD (4 workers).
# Detached, resumable (each step skips finished work). Launch: nohup bash queue3.sh >> queue.log 2>&1 &
cd /home/user/nova/nova/sulfur; . /tmp/claude-0/s/494505667444/scratchpad/venv/bin/activate; ulimit -s unlimited
export OMP_STACKSIZE=1G; ME=$$
(while kill -0 $ME 2>/dev/null; do sleep 1500; bash push.sh; done) &
echo "$(date +%H:%M) queue3 start"
python sample.py 4 > sample.log 2>&1; echo "$(date +%H:%M) sample done"
python sref.py 400 > sref3b_400K.log 2>&1; python sref.py 500 > sref3b_500K.log 2>&1; python summarize.py > /dev/null 2>&1
bash push.sh "sulfur: resampled amine/S8 clusters (GFN2)"; echo "$(date +%H:%M) sref3b done"
OMP_NUM_THREADS=4 python dft.py 4 >> dft.log 2>&1; python summarize.py > /dev/null 2>&1
bash push.sh "sulfur: DFT on resampled clusters"; echo "$(date +%H:%M) dft3b done"
export MELT_PS=5
for i in 1 2 3 4; do OMP_NUM_THREADS=1 python s8md.py >> s8md.log 2>&1 & sleep 5; done; wait
python summarize.py > /dev/null 2>&1; bash push.sh "sulfur: S8 reactive MD screen done"; echo "$(date +%H:%M) queue3 finished"
