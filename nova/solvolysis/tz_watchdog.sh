#!/bin/bash
# keep the TZVP PCM check running until it prints ALLDONE (survives the 2 h limit on tracked tasks)
cd /home/user/nova/solvolysis
. /tmp/claude-0/s/494505667444/scratchpad/venv/bin/activate
while ! grep -q ALLDONE qtz.log 2>/dev/null; do
  if ! pgrep -f dftqueue_tz.py >/dev/null; then OMP_NUM_THREADS=1 python dftqueue_tz.py 3 >> qtz.log 2>&1; fi
  sleep 30
done
