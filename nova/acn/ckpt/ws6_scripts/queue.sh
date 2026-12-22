#!/bin/bash
# Detached job queue (Container 6). Runs ts_opt.py jobs in value order, packing them under a 13 GB memory cap
# (at most 4 = cores). Retries a failed job once, then skips it. Pushes checkpoints every 25 min.
# Writes ~/WAKE (one line) on: queue empty, >3 failures in a row, disk >90%.
S=/tmp/claude-0/s/960124325837/scratchpad; A=/home/user/nova/acn; Q=$S/q; mkdir -p $Q
. /tmp/claude-0/s/494505667444/scratchpad/venv/bin/activate
export OMP_NUM_THREADS=1 PYSCF_MAX_MEMORY=3000; ulimit -s unlimited
JOBS="amm_PA_SN2 amm_PAchain_SN2 amm_PA1_NH4 amm_PN1Hplus_shuttle split_BN2 amm_BN2_shuttle amm_BN2_NH4 sn2C_diester_anion sn2C_triester_neutral amm_PN1_shuttle amm_SA1_shuttle
 NH3+cyanamide_NH4 NH3+cyanoacetylene_NH4 formamidine+HCN_NH4 NH3+HCN_formamidinium NH3+cyanamide_guanidinium
 NH3+cyanamide_amidine formamidine+cyanoacetylene_shuttle NH3+HCN NH3+cyanamide NH3+cyanoacetylene formamidine+HCN amm_SA1_NH4"
CAP=13000; MAXJ=3; last_sync=0; consec=0
log() { echo "$(date -u +%FT%TZ) $*" >> $S/events.log; }
wake() { [ -f ~/WAKE ] || { echo "$*" > ~/WAKE; log "WAKE $*"; }; }
key() { echo "$1" | tr '+' 'p'; }
pid_of() { pgrep -f "ts_opt.py $(echo "$1" | sed 's/+/\\+/g')\$" | head -1; }
default_est() { case $1 in *PN1*) echo 4700;; amm_PAchain*) echo 4200;; amm_*|split_*) echo 3200;; *) echo 2500;; esac; }
declare -A running started
while true; do
  date +%s > $S/heartbeat
  used=0; nrun=0
  for n in $JOBS; do
    k=$(key "$n"); p=$(pid_of "$n")
    if [ -n "$p" ]; then
      running[$k]=1; nrun=$((nrun+1))
      r=$(( $(ps -o rss= -p $p 2>/dev/null || echo 0) / 1024 )); pk=$(cat $Q/$k.peak 2>/dev/null || echo 0)
      [ $r -gt $pk ] && { pk=$r; echo $pk > $Q/$k.peak; }
      age=$(( $(date +%s) - ${started[$k]:-0} ))
      if [ $age -gt 7200 ]; then e=$pk; else e=$(default_est "$n"); [ $pk -gt $e ] && e=$pk; fi
      used=$((used + e))
    elif [ -n "${running[$k]}" ]; then
      unset running[$k]
      if [ -f "$A/ts/$n.json" ]; then log "RESULT $n"; consec=0
      else f=$(( $(cat $Q/$k.fail 2>/dev/null || echo 0) + 1 )); echo $f > $Q/$k.fail; consec=$((consec+1))
        log "FAIL#$f $n: $(grep -v '^\s*$' "$A/ts_$n.log" | tail -1 | cut -c1-150)"
        [ $f -ge 2 ] && log "SKIP $n after 2 failures"
        [ $consec -gt 3 ] && wake "queue.sh: more than 3 job failures in a row (see events.log)"
      fi
      $S/sync.sh >> $S/sync.log 2>&1; last_sync=$(date +%s)
    fi
  done
  pgrep -f extra_job.py >/dev/null && { used=$((used+3100)); nrun=$((nrun+1)); }   # PN1 thermochemistry cross-check
  pending=0
  for n in $JOBS; do
    k=$(key "$n")
    [ -n "${running[$k]}" ] || [ -f "$A/ts/$n.json" ] || [ $(cat $Q/$k.fail 2>/dev/null || echo 0) -ge 2 ] && continue
    pending=$((pending+1)); e=$(default_est "$n"); [ -f $Q/$k.peak ] && [ $(cat $Q/$k.peak) -gt $e ] && e=$(cat $Q/$k.peak)
    avail=$(awk '/MemAvailable/{print int($2/1024)}' /proc/meminfo)
    if [ $nrun -lt $MAXJ ] && [ $((used+e)) -le $CAP ] && [ $avail -gt $((e+500)) ]; then
      (cd $A && setsid nohup python ts_opt.py "$n" >> "ts_$n.log" 2>&1 < /dev/null &)
      sleep 3; running[$k]=1; started[$k]=$(date +%s); nrun=$((nrun+1)); used=$((used+e)); pending=$((pending-1))
      log "START $n (budget $used MB, $nrun running)"
    elif [ "$n" = amm_PN1_NH4 ]; then break   # hold the slot for the priority job
    fi
  done
  [ $nrun -eq 0 ] && [ $pending -eq 0 ] && wake "queue.sh: queue empty, all jobs done or skipped"
  d=$(df --output=pcent /home/user | tail -1 | tr -dc 0-9); [ $d -gt 90 ] && wake "queue.sh: disk ${d}% full"
  [ $(( $(date +%s) - last_sync )) -ge 1500 ] && { $S/sync.sh >> $S/sync.log 2>&1; last_sync=$(date +%s); }
  sleep 60
done
