#!/bin/bash
# Last 5 CP-MP2 pairs (BEt3 split bug fixed; Et-Ga MemoryError): 1 worker at 10 GB, then summary + push.
. /tmp/claude-0/s/494505667444/scratchpad/venv/bin/activate; export OMP_NUM_THREADS=1 MP2MEM=10000; ulimit -s unlimited
C=/home/user/nova/nova/cold; L=/tmp/claude-0/s/460430090452/scratchpad/logs; cd $C
for i in 1; do python mp2_corr.py > $L/mp2c_w$i.log 2>&1 & sleep 5; done; wait
python dative_window.py json > summary_dative.txt 2>&1
USE_MP2=0 python dative_window.py > summary_dative_b3only.txt 2>&1
grep -h FAIL $L/mp2c_*.log >> summary_dative.txt
cd /home/user/nova && git add nova/cold && git commit -qm "cold: MP2 corrections for BEt3 + Et-Ga pairs, summary" >/dev/null; git push -q origin ws7-cold
