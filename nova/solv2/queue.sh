#!/bin/bash
# WS2 one-shot queue (15 Dec, ~85 h). 3 DFT lanes + 1 xTB lane; each job retried once, then skipped and logged.
# Writes ~/WAKE (one line) on: queue empty, >3 failures in a row, disk >90%, or the calibration passes (needs new code).
# Resumable: every job skips finished work; relaunch with: setsid nohup ./queue.sh > logs/queue.out 2>&1 < /dev/null &
cd /home/user/nova/solv2
. /tmp/claude-0/s/494505667444/scratchpad/venv/bin/activate
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYSCF_MAX_MEMORY=3000 WS2_SOLV=HF; ulimit -s unlimited
LOG=logs/queue.log; FC=work/failcount; mkdir -p work; echo 0 > $FC
wake() { echo "$(date -u +%d-%H:%M) $1" >> ~/WAKE; echo "WAKE: $1" >> $LOG; }
job() {  # job <name> <command...>
  local n=$1; shift
  local du=$(df --output=pcent /home/user | tail -1 | tr -dc 0-9); [ "$du" -gt 90 ] && wake "disk ${du}% full"
  for a in 1 2; do
    echo "$(date -u +%d-%H:%M) start $n (try $a)" >> $LOG
    if "$@" >> logs/q_$n.log 2>&1; then echo "$(date -u +%d-%H:%M) ok $n" >> $LOG; echo 0 > $FC; return 0; fi
  done
  local c=$(( $(cat $FC) + 1 )); echo $c > $FC
  echo "$(date -u +%d-%H:%M) FAILED $n (skipped)" >> $LOG
  [ $c -gt 3 ] && wake "more than 3 jobs failed in a row (last: $n)"
  return 1
}
waitpid() { while kill -0 $1 2>/dev/null; do sleep 300; done; }
opt_done() { python - <<'P'
import json, glob, sys
fs = glob.glob("prot2_svp/*.json"); sys.exit(0 if len(fs) >= 10 else 1)
P
}
dft_done() { python - <<'P'
import json, glob, sys
fs = glob.glob("prot2_svp/*.json"); sys.exit(0 if len(fs) >= 10 and all("dG_pcm" in json.load(open(f)) for f in fs) else 1)
P
}
verdict() { python - <<'P'
import json
d = json.load(open("prot2_calib_svp.json")); errs = []
def walk(x):
    if isinstance(x, dict):
        for k, v in x.items():
            if "err" in k.lower() and isinstance(v, (int, float)): errs.append(abs(v))
            else: walk(v)
    elif isinstance(x, list):
        for v in x: walk(v)
walk(d); m = max(errs) if errs else 999
if m <= 15:
    open("/root/WAKE", "a").write(f"calibration PASSED (max |err| {m:.1f}): build link clusters (new code needed)\n")
else:
    open("RESULTS.md", "a").write(f"\n- H2SO4 link protonation (relative n=3 scheme), SVP-reoptimised calibration: max pairwise |err| = {m:.1f} kJ/mol > 15, "
        "so link protonation is **not computable** at this level (protocol stop). Literature pKBH+ instead: N-methylacetamide -0.42, "
        "1,3-dimethylurea 0.1 (O-protonation); both are fully protonated in 100% H2SO4 (H0 -12.0).\n")
print("max err", m)
P
}

[ -n "$ADOPT" ] || pkill -f 'prot2_reopt.py opt' ; sleep 5          # old single-lane run; it resumes from its trajectory under the queue
# lane 4 (xTB core): GFN2 for the extension species
( job ext_xtb python ext.py xtb ) &
# lane 1: calibration opt -> dft -> report -> verdict
( [ -n "$ADOPT" ] && waitpid $ADOPT   # calibration process kept from the previous queue
  job prot_opt python prot2_reopt.py opt
  until opt_done; do sleep 600; job prot_opt python prot2_reopt.py opt; done
  job prot_dft python prot2_reopt.py dft
  until dft_done; do sleep 600; job prot_dft python prot2_reopt.py dft; done
  job prot_report python prot2_reopt.py report && job verdict verdict
  job ext_dft1 python ext.py dft ) &
# lanes 2, 3: TS follow-ups (precx.py: P-N scan -> HF_PA1_v2; B-N pre-complex), then share the calibration, then the extension
rest() { job prot_opt python prot2_reopt.py opt; job ext_dft python ext.py dft
  opt_done && job prot_dft python prot2_reopt.py dft; job ext_dft python ext.py dft; }
( job ts_PN2 bash -c "cd ts2 && python ts3.py HF_PN2"; rest ) &
( job ts_POC2 bash -c "cd ts2 && python ts3.py HF_POC2"; rest ) &
wait
job ext_table python ext.py table
(cd ts2 && ls ts) > logs/ts_done.txt
python analyze.py > logs/table.txt 2>&1
wake "queue empty: all jobs done (see logs/queue.log)"
