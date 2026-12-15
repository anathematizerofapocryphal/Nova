# WS2 (solv2) handoff: how to resume on a fresh machine
1. `git clone https://github.com/anathematizerofapocryphal/Nova nova_repo && cd nova_repo && git checkout ws2-solvents && bash setup.sh`
2. `cd nova/solv2 && setsid nohup ./launch.sh > logs/launch.out 2>&1 < /dev/null &`. It resumes everything left:
   - HF barriers (ts2/run_ts.sh -> ts2/ts_opt.py, WS2_SOLV=HF): per-displacement FD gradients in
     ts2/work_tsopt/<rxn>/fd_0|fd_final/*.npy (geometry fixed in X.npy), hess0.txt, geomeTRIC trajectory parts, scf.chk.
     Results go to ts2/ts/<rxn>.json.
   - H2SO4 protonation calibration, step 3b (prot2_reopt.py opt|dft|report): SVP re-optimisation trajectories and
     chkfiles in work/prot2_svp/, results in prot2_svp/ and prot2_calib_svp.json. Go criterion: all pairwise |err|
     <= 15 kJ/mol, else report "not computable" (see RESULTS.md).
   On a fresh machine first restore checkpoints: `cp -a ckpt/ts2_work_tsopt/. ts2/work_tsopt/; mkdir -p work/prot2_svp; cp -a ckpt/work_prot2_svp/. work/prot2_svp/`
3. Keep-awake: two background tasks at all times, each with the 2 h maximum timeout, started about 1 h apart. One is
   `./ckpt_push.sh` (pushes checkpoints every 25 min), the other a status watcher. Relaunch each when it ends.
4. Limits: <= 3 DFT processes, PYSCF_MAX_MEMORY=3000 (already set in launch.sh).
Done already: the full solvolysis/insertion table (analyze.py -> solv2.json, RESULTS.md).

## Budget mode (15 Dec 04:30)
Checkpoint pushes run in a detached loop: `setsid nohup ./ckpt_loop.sh > logs/ckpt_loop.log 2>&1 < /dev/null &` (relaunch after a container restart). One Claude keep-awake only: `sleep 7140; git add/commit/push`.
Decision 04:36: the 3-hourly "Container 2 keeper" scheduled task is kept. The user approved it, and deleting a scheduled task needs the user's own say-so, not a relayed message. Keeper turns get a one-line reply only.
Decision 12:15: coordinator follow-ups run as 3rd DFT process: ts2/precx.py (PAO pre-complex intrinsic barrier, then P-N DFT relaxed scan -> new TS HF_PA1_v2). Relaunch: cd ts2 && setsid nohup bash -c "<venv+env as run_ts.sh>; python precx.py" >> ts_c.log 2>&1 &  (resumes).
Decision 21:10: B-N TS sits below the separated reactants (-4.0), so the same pre-complex check is running as the 3rd DFT process (precx.py HF_BN_shuttle, log ts2/ts_d.log).
