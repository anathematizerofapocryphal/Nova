# START HERE (22 Dec 14:50 UTC, written for the new coordinator)
**Running:** H2SO4 protonation calibration only (prot2_reopt.py opt, 3 DFT lanes). 3 of 10 clusters optimised, 3 in progress, 4 not started.
Next steps are automatic: energies, report, verdict in RESULTS.md. No result yet, so nothing to conclude about protonation in H2SO4.
**Paused, not running:** both HF barrier reruns (ts2/PAUSED). To resume: delete that file, run ts2/ts3.py HF_PN2 and HF_POC2.
**Not started:** DFT stage of ext.py (trace-water hydrolysis, IL-like dielectrics).
**Resume after a restart:** `cd nova/solv2`, start queue.sh and ckpt_loop.sh detached (setsid nohup). launch.sh in step 2 below is out of date.

Points for the main handoff documents:
- P-O-C in HF: use **-17.0** (trimethyl phosphate), not -35. My -35 is a P-CH3 model compound, the same problem as P-N (-48.7 model vs **-31.6** real).
  Both rows are model compounds in every solvent of my table, not only HF. HANDOFF_DETAILED.md still quotes -49 for P-N in its backbone survival paragraph (about line 322).
- **HF is not settled** (checked against main d1ec0b42, 22 Dec 19:52). HANDOFF_COORDINATOR.md line 319 says it is. Withdrawing the two "fails in HF" verdicts
  leaves P-N, P-O-C and B-N with no valid TS at all, so there is no kinetic verdict either way; both reruns are paused. The HF verdict in HANDOFF_DETAILED.md
  (line 336, "barrier too low") still uses the withdrawn numbers.
- Amide in HF at about -20 is an estimate from aqueous pKs on the H0 scale, not a calculation. Treat its sign as likely, not settled.

Answers to the previous coordinator's questions:
1. Firm up amide in HF with one calculation: yes, worth doing, after the H2SO4 verdict. It needs the same cluster method, so it only makes sense if the calibration passes.
2. ts2/conn.py and ts2/guess2.py on main: fine to copy from this branch; I have not pushed to main.
3. Bond check in soft_scan: see the 22 Dec 04:46 section below (start, every scan step, end point, then the TS).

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

## PAUSED 15 Dec 22:25 UTC (budget cut, until after the weekly reset on Sun 20 Dec 12:00 UTC)
Detached workers and ckpt_loop.sh are left running until the container is reclaimed. Every piece checkpoints into
nova/solv2/ckpt/ (pushed every 25 min). The "Container 2 keeper" scheduled task (trig_01Ggdtw87hSyPmE2RV9XMNGM) is disabled, not deleted; re-enable it on resume.
Resume steps (fresh container):
1. Clone, `git checkout ws2-solvents`, `bash setup.sh`; `git pull --no-rebase origin main`.
2. Restore checkpoints: `cp -a nova/solv2/ckpt/ts2_work_tsopt/. nova/solv2/ts2/work_tsopt/` and `cp -a nova/solv2/ckpt/work_prot2_svp/. nova/solv2/work/prot2_svp/`.
3. Env: venv + `OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYSCF_MAX_MEMORY=3000 WS2_SOLV=HF; ulimit -s unlimited`. At most 3 DFT processes.
4. Relaunch, all detached (setsid nohup ... < /dev/null &); each resumes:
   a. `cd nova/solv2 && (python prot2_reopt.py opt; python prot2_reopt.py dft; python prot2_reopt.py report) >> logs/prot2_svp.log 2>&1` (H2SO4 calibration go/no-go; only 1 of 10 clusters done; slow).
   b. `cd nova/solv2/ts2 && python precx.py >> ts_c.log 2>&1`. To do: P-N DFT relaxed scan (4 of 6 points done, work_tsopt/HF_PA1_shuttle/dftscan), then the new TS HF_PA1_v2.
   c. `cd nova/solv2/ts2 && python precx.py HF_BN_shuttle >> ts_d.log 2>&1`. To do: the B-N pre-complex intrinsic barrier (-> ts/HF_BN_precx.json).
   d. `cd nova/solv2 && setsid nohup ./ckpt_loop.sh > logs/ckpt_loop.log 2>&1 < /dev/null &`
5. Done so far: the P-O-C pre-complex barrier in HF is +7.7 kJ/mol (fails; threshold 134-144). B-N TS at -4.0 vs separated is tentative.
6. Then: apply the calibration go/no-go, add the P-N and B-N verdicts to RESULTS.md, and write the final backbone-by-solvent summary.

## RESUMED 15 Dec 22:35 UTC: unattended queue until Sun 20 Dec 12:00 UTC (this replaces the pause)
The container restarted at 22:31, and everything resumed from checkpoints. ONE detached script now chains all the work:
`cd nova/solv2 && setsid nohup ./queue.sh > logs/queue.out 2>&1 < /dev/null &` plus `setsid nohup ./ckpt_loop.sh ...` (push every 25 min).
Lanes: (1) calibration opt -> dft -> report -> verdict (auto-writes the "not computable" line, or WAKE if it passes);
(2) precx.py: P-N DFT scan -> HF_PA1_v2 TS; (3) B-N pre-complex (done) -> shared calibration opt; then the extension
ext.py (trace-water hydrolysis of every link in 8 solvents + IL eps 10/12/15) in the free lanes; (4) xTB lane.
Lock files in work/locks stop lanes from doubling up on a task. Problems write ~/WAKE. Log: logs/queue.log.
The keep-awake is a Haiku subagent that waits on ~/WAKE.

## 22 Dec 03:55 UTC: TS convergence fix (READ FIRST; overrides the barrier results quoted above)
None of the HF TS searches had converged (80-step limit accepted as converged). "P-O-C fails" and "B-N fails" are withdrawn.
ts_opt.py, precx.py and prot2_reopt.py now check convergence. queue.sh lanes: calibration; precx.py PA1 (HF_PA1_v2);
precx.py HF_PAO_shuttle then HF_BN_shuttle. Restart after a container loss: queue.sh + ckpt_loop.sh, as above (they resume).

## 22 Dec 04:40 UTC: HF barriers paused, all 3 DFT lanes on the H2SO4 calibration
ts2/PAUSED makes precx.py exit at once; delete it to resume the HF TS runs (P-O-C is nearly converged). After the calibration
the lanes run ext.py (trace water, IL eps). No amide/sulfenamide barriers in HF: see the reversibility check in RESULTS.md.

## 22 Dec 04:45 UTC: HF barriers restarted from new guesses (replaces the two 22 Dec notes above)
The stop was retracted. Old HF geometries are on wrong paths: do not resume them (precx.py is obsolete). Lanes: calibration;
ts3.py HF_PN2; ts3.py HF_POC2 (both resume), then shared calibration and ext.py. B-N needs no TS run (see RESULTS.md).
Restart after a container loss: queue.sh + ckpt_loop.sh.

## 22 Dec 04:46 UTC: HF barriers paused again, H2SO4 calibration first (coordinator)
ts3.py HF_PN2 / HF_POC2 stopped at their first Hessian, with the new guesses saved. To resume: delete ts2/PAUSED, run both. Old HF runs stay obsolete.
Reply owed to the coordinator at the next H2SO4 break (5 lines max): amide-in-HF firm-up calculation yes/no; P-CH3 model rows are P-N and P-O-C, in every solvent.
Also owed at that break: (a) ts2/conn.py + ts2/guess2.py are only on ws2-solvents; the coordinator wants them on main as the one shared check. (b) View on soft_scan: test bonds (all atoms, H included) at three points: the start complex must equal the reactant (else fail before scanning); each scan step may differ only in the forming/breaking bonds; the end point must equal the product. Then the TS must have one imaginary mode and minimise to the reactant on one side.
