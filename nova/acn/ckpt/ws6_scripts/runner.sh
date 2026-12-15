#!/bin/bash
# Detached job runner: starts queued TS jobs when the memory budget allows, pushes checkpoints every 25 min,
# and writes events (result / crash) to events.log for the watcher.
S=/tmp/claude-0/s/960124325837/scratchpad; A=/home/user/nova/acn
. $S/../../494505667444/scratchpad/venv/bin/activate 2>/dev/null || . /tmp/claude-0/s/494505667444/scratchpad/venv/bin/activate
export OMP_NUM_THREADS=1 PYSCF_MAX_MEMORY=3000; ulimit -s unlimited
ALL="amm_PA1_shuttle amm_SA1_shuttle amm_BN2_shuttle amm_PN1_shuttle amm_PA1_NH4 amm_SA1_NH4 amm_BN2_NH4 amm_PN1_NH4"
CAP=13000; MAXJ=4; last_sync=$(date +%s)
est() { case $1 in *PN1*) echo 5600;; *) echo 3500;; esac; }
pid_of() { pgrep -f "ts_opt.py $1\$" | head -1; }
declare -A seen
while true; do
  used=0; nrun=0
  for n in $ALL; do
    p=$(pid_of $n)
    if [ -n "$p" ]; then
      nrun=$((nrun+1)); seen[$n]=1
      r=$(( $(ps -o rss= -p $p 2>/dev/null || echo 0) / 1024 )); e=$(est $n); used=$((used + (r>e ? r : e)))
    elif [ -n "${seen[$n]}" ]; then
      unset seen[$n]
      if [ -f $A/ts/$n.json ]; then echo "$(date -u +%FT%TZ) RESULT $n" >> $S/events.log
      else echo "$(date -u +%FT%TZ) CRASH $n: $(tail -1 $A/ts_$n.log)" >> $S/events.log; touch $S/stop_$n; fi
      $S/sync.sh >> $S/sync.log 2>&1; last_sync=$(date +%s)
    fi
  done
  for n in $ALL; do
    [ -n "$(pid_of $n)" ] || [ -f $A/ts/$n.json ] || [ -f $S/stop_$n ] || {
      e=$(est $n); avail=$(awk '/MemAvailable/{print int($2/1024)}' /proc/meminfo)
      if [ $nrun -lt $MAXJ ] && [ $((used+e)) -le $CAP ] && [ $avail -gt $e ]; then
        (cd $A && setsid nohup python ts_opt.py $n >> ts_$n.log 2>&1 < /dev/null &)
        echo "$(date -u +%FT%TZ) START $n (budget $((used+e)) MB)" >> $S/events.log
        nrun=$((nrun+1)); used=$((used+e)); sleep 5
      fi; }
  done
  if [ $(( $(date +%s) - last_sync )) -ge 1500 ]; then $S/sync.sh >> $S/sync.log 2>&1; last_sync=$(date +%s); fi
  sleep 60
done
