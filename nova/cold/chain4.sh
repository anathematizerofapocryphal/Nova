#!/bin/bash
# Re-run the CP-MP2 pairs that hit MemoryError at 3 GB (bulky + Ga), 2 workers at 5.5 GB, then summary + push.
. /tmp/claude-0/s/494505667444/scratchpad/venv/bin/activate; export OMP_NUM_THREADS=1 MP2MEM=5500; ulimit -s unlimited
C=/home/user/nova/nova/cold; L=/tmp/claude-0/s/460430090452/scratchpad/logs; cd $C
for i in 1 2; do python mp2_corr.py > $L/mp2b_w$i.log 2>&1 & sleep 5; done; wait
python dative_window.py json > summary_dative.txt 2>&1
USE_MP2=0 python dative_window.py > summary_dative_b3only.txt 2>&1
grep -h FAIL $L/mp2b_*.log >> summary_dative.txt
cd /home/user/nova && git add nova/cold && git commit -qm "cold: MP2 corrections for bulky pairs, summary" >/dev/null; git push -q origin ws7-cold
