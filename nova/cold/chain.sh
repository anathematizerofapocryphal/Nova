#!/bin/bash
# Detached job chain for ws7-cold: wait for the dative.py workers, then run the bulky queue on 4 workers,
# then write the window/letter summary to cold/summary_dative.txt and commit + push it.
. /tmp/claude-0/s/494505667444/scratchpad/venv/bin/activate; export OMP_NUM_THREADS=1; ulimit -s unlimited
C=/home/user/nova/nova/cold; L=/tmp/claude-0/s/460430090452/scratchpad/logs
while pgrep -f "python dative.py" >/dev/null; do sleep 60; done
cd $C; for i in 1 2 3 4; do python dative_bulky.py > $L/bulky_w$i.log 2>&1 & sleep 3; done; wait
python dative_window.py json > summary_dative.txt 2>&1
grep -h FAIL $L/*.log >> summary_dative.txt
cd /home/user/nova && git add nova/cellmodels/dative/*.json nova/cold && git commit -qm "cold: dative + bulky screen finished, summary" >/dev/null; git push -q origin ws7-cold
