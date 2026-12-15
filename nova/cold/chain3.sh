#!/bin/bash
# Replaces chain2.sh (a DFT worker was OOM-killed at 4 workers + MP2; 15 GB box, ~3.7 GB per DFT job).
# Wait for chain.sh, re-run any species left behind by a killed worker (stale claims), then CP-MP2 on 3 workers,
# then rewrite the summary and push.
. /tmp/claude-0/s/494505667444/scratchpad/venv/bin/activate; export OMP_NUM_THREADS=1; ulimit -s unlimited
C=/home/user/nova/nova/cold; L=/tmp/claude-0/s/460430090452/scratchpad/logs
while pgrep -f "chain.sh|python dative.py|dative_bulky.py|val_mp2.py" >/dev/null; do sleep 60; done
cd $C; rmdir dative_bulky/claim_* ../cellmodels/dative/claim_* mp2corr/claim_* 2>/dev/null
python dative_bulky.py > $L/bulky_sweep.log 2>&1
(cd ../cellmodels && python dative.py > $L/dative_sweep.log 2>&1)
for i in 1 2 3; do python mp2_corr.py > $L/mp2_w$i.log 2>&1 & sleep 3; done; wait
rmdir mp2corr/claim_* 2>/dev/null; python mp2_corr.py > $L/mp2_sweep.log 2>&1
python dative_window.py json > summary_dative.txt 2>&1
USE_MP2=0 python dative_window.py > summary_dative_b3only.txt 2>&1
grep -h FAIL $L/*.log >> summary_dative.txt
cd /home/user/nova && git add nova/cellmodels/dative/*.json nova/cold && git commit -qm "cold: MP2-corrected dative summary" >/dev/null; git push -q origin ws7-cold
