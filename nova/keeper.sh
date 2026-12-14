#!/bin/bash
# Keeps 4 cores busy until Sun 13 Dec 2026 12:00 UTC (= 6 AM CST). No Claude needed.
DEADLINE=$(date -d "2026-12-20 12:00 UTC" +%s)
V=/tmp/claude-0/s/494505667444/scratchpad/venv/bin/activate
. $V; export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; ulimit -s unlimited
LOG=/home/user/nova/keeper.log; last_bk=0; w=3
while [ $(date +%s) -lt $DEADLINE ]; do
  nq=$(pgrep -fc "queue.py jobsA.txt"); nr=$(pgrep -fc "readout_(prio|switch|all).py|site_md.py|ts_opt.py")
  njobs=$(grep -v '^#' foldscreen/jobsA.txt | grep -vc '^\s*$'); ncl=$(ls foldscreen/claims | wc -l)
  free=$((4 - nq - nr))
  if [ $free -gt 0 ] && [ $(pgrep -fc "readout_all.py") -eq 0 ] && ! grep -q ALLDONE inorganic/readout_all.log 2>/dev/null ; then
    (cd inorganic && nohup nice -n 5 python readout_all.py >> readout_all.log 2>&1 &); free=$((free-1)); echo "$(date -u) start readout_all" >> $LOG
  fi
  while [ $free -gt 0 ] && [ $ncl -lt $njobs ]; do
    (cd foldscreen && nohup python queue.py jobsA.txt >> logs/worker$w.out 2>&1 &); echo "$(date -u) start queue worker $w" >> $LOG
    w=$((w+1)); free=$((free-1)); sleep 5
  done
  now=$(date +%s)
  if [ $((now - last_bk)) -gt 21600 ]; then
    (cd foldscreen && timeout 1200 python analyze.py > analyze_A.txt 2>/dev/null; timeout 1200 python display.py > display_A.txt 2>/dev/null)
    (cd inorganic && python analyze_readout.py > readout_table.txt 2>/dev/null)
    python3 backup_build.py >> $LOG 2>&1; last_bk=$now; echo "$(date -u) backup built; jobs $ncl/$njobs" >> $LOG
  fi
  sleep 300
done
echo "$(date -u) deadline reached; keeper exits (running jobs left alone)" >> $LOG
