#!/bin/bash
# Task 4b: bulky exchange scans (quin/BMe3, NEt3/GaMe3) in parallel, plus scan-frame estimate for NMe3/BMe3; then summary + push.
. /tmp/claude-0/s/494505667444/scratchpad/venv/bin/activate; export OMP_NUM_THREADS=1; ulimit -s unlimited
C=/home/user/nova/nova/cold; L=/tmp/claude-0/s/460430090452/scratchpad/logs; cd $C
(python exchange_bulky.py NMe3_x_NMe3-BMe3 quin_x_quin-BMe3 > $L/exb1.log 2>&1) &
sleep 20; (python exchange_bulky.py NEt3_x_NEt3-GaMe3 > $L/exb2.log 2>&1) &
wait
grep -h -E "^(NMe3|quin|NEt3)_x|FAIL" $L/exb1.log $L/exb2.log > summary_exchange_bulky.txt
cd /home/user/nova && git add nova/cold && git commit -qm "cold: bulky exchange scans" >/dev/null; git push -q origin ws7-cold
