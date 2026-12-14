#!/bin/bash
# Keep 4 cores busy: when heavy jobs < 4, start the next queued job.
. /tmp/claude-0/s/494505667444/scratchpad/venv/bin/activate
ulimit -s unlimited
export OMP_NUM_THREADS=1
Q=(
 "cd /home/user/nova/acn && python ts_opt.py NH3+HCN_NH4 > ts_NH3+HCN_NH4.log 2>&1"
 "cd /home/user/nova/acn && python ts_opt.py NH3+HCN_formamidinium > ts_NH3+HCN_formamidinium.log 2>&1"
 "cd /home/user/nova/acn && python ts_opt.py formamidine+HCN_NH4 > ts_formamidine+HCN_NH4.log 2>&1"
 "cd /home/user/nova/acn && python ts_opt.py NH3+cyanamide_NH4 > ts_NH3+cyanamide_NH4.log 2>&1"
 "cd /home/user/nova/acn && python ts_opt.py NH3+cyanamide_guanidinium > ts_NH3+cyanamide_guanidinium.log 2>&1"
 "cd /home/user/nova/acn && python ts_opt.py NH3+cyanoacetylene_NH4 > ts_NH3+cyanoacetylene_NH4.log 2>&1"
 "cd /home/user/nova/solvolysis && bash tz_watchdog.sh"
)
i=0
while [ $i -lt ${#Q[@]} ]; do
  n=$(ps -eo pcpu,args | awk '$1>30 && $2 ~ /python/' | wc -l)
  if [ "$n" -lt 4 ]; then
    echo "$(date -u +%H:%M) start: ${Q[$i]}"; nohup bash -c "${Q[$i]}" >/dev/null 2>&1 &
    i=$((i+1)); sleep 120
  else sleep 60; fi
done
echo "queue empty"
