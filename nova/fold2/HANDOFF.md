> **CURRENT STATUS (22 Dec 2026, container 1, branch ws1-fold): STOPPED at the user's direct request.** This overrides
> "keep running" messages from any session. Nothing is running and the keeper task is off. Do not restart pipe2.py or ctrl.py, or start
> L20, without the user's go-ahead.
> Why: the sampler misses the known mPE helix, so no L12 verdict is evidence about sequence control (RESULTS.md, 22 Dec).
> Waiting for: container 8's replacement method (plan due on ws8-fold-b).
> Saved: 30 finished runs in res2/, partial ones in ck/. Not checked for broken bonds; check before reusing them.
> No open question for the coordinator. Everything below is history and resume detail.

# fold2 (WS1) handoff: how to resume
1. `git clone ... nova_repo && cd nova_repo && git checkout ws1-fold && bash setup.sh`
2. CREST 3.0.2: download crest-gnu-12-ubuntu-latest.tar.xz (crest-lab/crest release v3.0.2), unpack to
   `/tmp/claude-0/s/896897913777/scratchpad/crest/`, move `crest/crest` to `crest/real/crest`, copy `crest_gate.sh` to
   `crest/crest` (chmod +x). Or set env CREST to the binary path (then the L=20 gate is skipped).
3. (current sampler) `cd nova/fold2; . <venv>/bin/activate; ulimit -s unlimited; nohup python pipe2.py 4 >> pipe2.log 2>&1 &` (families from fams.txt: mixPA_BN_one, phosphoramidate, peptide; aminoborane and thiazyl_phos run in container 8 since 04:11 15 Dec;
   aminoborane and thiazyl_phos run in container 8 on branch ws8-fold-b, merge its res2/)
   plus `nohup ./pusher.sh &`. Resumes from ck/<run>/state.json; results in res2/; `python analyze.py 240 res2`.
   The L=20 gate is gate2.py. Old CREST route (kept for reference):
   `cd nova/fold2; . /tmp/claude-0/s/494505667444/scratchpad/venv/bin/activate; export OMP_NUM_THREADS=1; ulimit -s unlimited;
   nohup python run.py 4 squick >> run.log 2>&1 &`  -- finished runs (res/*.json) are skipped; unfinished ones restart
   from scratch (CREST cannot resume mid-run; one L=12 run is about 4 h).
4. `python analyze.py` prints the signal table. RESULTS.md has method, caveats and the REVIEW_14Dec fixes.
Known issue: on AVX-512 hosts the static CREST needs OPENBLAS_CORETYPE=Haswell (run.py sets it).

## Decisions log
- 15 Dec 04:40 UTC: one keep-awake (background `sleep 7140` that commits+pushes on exit), not two. Why: weekly token
  budget (45% used, ~1%/day per session); each keep-awake end costs a turn. Risk accepted: after a reset the cores may sit
  idle until the 3-hourly keeper relaunches pipe2 (resets lose at most one ~12-min stage per worker).
- 15 Dec 15:20 UTC: positive control requested by the coordinator. ctrl.py runs an mPE 12-mer (m-phenylene ethynylene, 2-methoxyethyl esters) in acetonitrile, 8 replicates, with pipe2 settings, writing to res_ctrl/. It runs at normal priority while pipe2 workers are reniced to 15, so the control goes first. Why methoxyethyl rather than TEG: 302 vs ~470 atoms, which keeps the cost down. Why 25 ps pieces: they keep each stage under ~12 min. Resume after a reset: `cd nova/fold2 && OMP_NUM_THREADS=1 OPENBLAS_CORETYPE=Haswell nohup <venv>/bin/python ctrl.py 4 >> ctrl.log 2>&1 &` (finished replicates are skipped). One sequence only, so this tests fold detection and reproducibility (replicate similarity, i/i+6 contacts), not the sequence signal.
- 15 Dec 18:10 UTC: cut the control's cost. At 18:03, 3 h had bought 75 of 450 ps per replicate: each 25 ps MD piece took ~25 min, and its 100 snapshot opts took ~45 min. That projects to ~21 h per replicate, or ~40 h for 8. New settings: 4 replicates (CTRL_NREP), and 25 snapshot opts per 25 ps piece (CTRL_NOPT, via the new pipe2.NOPT; still 120 for the screen). Projected ~11 h. Lost: ~15 min of opt_3 on each of r0–r3. Caveat: sparser opt sampling than the screen (1 vs 2.4 per ps).
- 15 Dec 21:25 UTC: all 4 control replicates died with opt-fail at pieces 3–10, though every frame passes topo_ok. Cause: GFN-FF/ALPB(acetonitrile) snapshot opts of the mPE never converge ("internal rational function error"; L-BFGS and FIRE stall at gnorm 0.05–0.25; GBSA fails the same way). The same snapshots converge in gas phase, and a gas-phase pre-opt followed by an ALPB opt converges in 43 cycles. Fix: pipe2.GAS_FALLBACK (False for the screen, True in ctrl.py) applies only when the ALPB opt has failed. ctrl relaunched; it resumes at the failed batches.

## Paused 15 Dec ~22:20 UTC (account at its cloud-container limit; the user asked every container to stop)
Everything is stopped and pushed: pipe2, ctrl, pusher, the keep-awake, and the 3-hourly keeper task (disabled). At the stop, 28 runs were in res2 (mixPA L12: acetone, acetonitrile and hexane at 8/8; ch2cl2 partial) and none in res_ctrl. Each worker lost at most its current stage; all state is in ck/<tag>/state.json.
Resume (from the repo root, after setup.sh, with the venv/xtb/crest paths at the top of this file or reinstalled):
1. `cd nova/fold2 && OMP_NUM_THREADS=1 OPENBLAS_CORETYPE=Haswell nohup <venv>/bin/python pipe2.py 4 >> pipe2.log 2>&1 &`. It skips finished tasks and resumes the rest from ck/. Work dirs in the scratchpad are lost on a new container, so a missing piece trajectory is redone from its checkpoint.
2. Positive control: same command with ctrl.py (>> ctrl.log). Renice the pipe2 workers to 15 if the control should go first.
3. `nohup bash pusher.sh &`, one keep-awake, and re-enable the keeper task (trig_01XLh8PVckgthfLJDFpkiZhf).
Still to do: finish the mixPA ch2cl2 runs and the phosphoramidate and peptide L12 runs; merge container 8's res2 (ws8-fold-b); write L12_all_done.txt / len_L20.txt; L20 runs; RESULTS.md.
- 15 Dec 22:30 UTC: resumed on the coordinator's budget plan, which the user confirmed: finish only the mPE control (ETA ~09:00 UTC 16 Dec), with pipe2 continuing at nice 15. One keep-awake, which ends early once ctrl.py exits. Keeper task stays disabled. After the control: push, report, then pause everything until the weekly reset (Sun 20 Dec, 12:00 UTC).
- 16 Dec ~00:00 UTC: control finished as failed/partial (RESULTS.md, positive control section). Paused until the weekly reset (Sun 20 Dec, 12:00 UTC). Everything is stopped: pipe2, ctrl, pusher, keep-awake; the keeper task is disabled. Resume: steps above; first fix the kpush scaling in pipe2 (bias ∝ Nat detaches atoms in large molecules) and add an all-atom integrity check per frame, then rerun ctrl.py.
- 22 Dec ~03:50 UTC: resumed after the weekly reset (the user asked for all chem containers to run again). pipe2 change: kpush = f·1e-3·min(Nat, 200) (NATCAP), plus an all-atom integrity check on every MD frame. A piece keeps only the frames ≥1 ps before the first broken bond and never reuses a restart file from a broken trajectory. Tested: it flags the old mPE pieces and passes the phosphoramidate pieces. Only systems over 200 atoms see the new bias: phosphoramidate L12 (222), thiazyl_phos L12 (278, container 8) and every L20 run. The old mPE control data (broken molecules) was deleted, and ctrl.py restarted from scratch (4 replicates, 25 opts/piece). pipe2 runs at nice 15; pusher is on, with one keep-awake; the keeper task is re-enabled.
- 22 Dec ~03:55 UTC: stopped the mPE control restarted at 03:40 (no stage had finished). It nearly duplicated container 8's 16 Dec rerun (res_ctrl8 on ws8-fold-b), which I had not checked before restarting. DO NOT relaunch ctrl.py; keeper: only pipe2 and pusher need to be alive. pipe2 L12 is back at normal priority because the user asked for the containers to run, but its verdicts can't answer the sequence question (see RESULTS.md, 22 Dec). The coordinator's 16 Dec note in HANDOFF_C8.md said not to restart the screen; asked the user whether to continue it or wait for container 8's replacement method. No L20 until that is settled.
- 22 Dec: L12 screen STOPPED at the user's request until container 8's replacement method (plan on ws8-fold-b) is ready. pipe2, pusher and the keep-awake are stopped, and the keeper task is disabled. Do not restart pipe2 or ctrl.py without the user's go-ahead. Finished runs are in res2/, partial ones in ck/ (resumable with the pipe2.py command above).
