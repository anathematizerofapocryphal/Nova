#!/bin/bash
# conformer sampling at n=40 was not converged (seed 0 vs 1 disagree by >10 kJ/mol); rerun at n=300, two seeds
. /tmp/claude-0/s/494505667444/scratchpad/venv/bin/activate
cd /home/user/nova/inorganic
python tactic_mmff.py every 10 300 0
python tactic_mmff.py every 10 300 1
echo TACTIC_ALLDONE
