# HANDOFF (ws6-barriers, Container 6)

Job: 8 NH3 link-decay barriers, `amm_{PA1,SA1,BN2,PN1}_{shuttle,NH4}`, via `nova/acn/ts_opt.py`. Taken over from Container 0.
Target: the decay barrier must be >= 103-118 kJ/mol in NH3 at 240 K (nova/cellmodels/RESULTS.md). B3LYP probably reads 10-20 kJ/mol low.

## How to resume on a fresh container
1. Clone the repo, `bash setup.sh`, then `git checkout ws6-barriers`.
2. Copy each `nova/acn/ckpt/<name>/` into `nova/acn/work_tsopt/<name>/` (work_tsopt is gitignored).
3. `. /tmp/claude-0/s/494505667444/scratchpad/venv/bin/activate; export OMP_NUM_THREADS=1 PYSCF_MAX_MEMORY=3000; ulimit -s unlimited`
4. `cd nova/acn && nohup python ts_opt.py <name> >> ts_<name>.log 2>&1 &` (one job per process, at most 4 at a time, under ~13 GB in total).

## Status (updated on each push)
- 04:12Z: PA1/SA1/BN2 shuttle resumed from ws0-ckpt (rows 13/75, 15/69, 14/84 of the guess Hessian). Each gradient takes about 2-5 min.
- PN1 shuttle and all 4 NH4 jobs have not started. ws0-ckpt had no checkpoints for them.
- Results: none yet. They will go in `nova/acn/ts/<name>.json`.
- 04:15Z: a detached `runner.sh` (copy in nova/acn/ckpt/ws6_scripts/) starts queued jobs when the 13 GB budget allows. It counts 3.5 GB per job (5.6 GB for PN1), keeps at most 4 running, runs sync.sh (checkpoint push) every 25 min, and writes START/RESULT/CRASH lines to events.log in the scratchpad. With three jobs running, the fourth stays queued until one finishes. On a new container, fix the paths in the scripts first.
- 10:06Z: guess Hessians are at BN2 56/84, PA1 52/75 and SA1 62/69 rows, about 7 rows/h each. Rough per-job estimate: guess Hessian plus TS search (each step about 4 min) plus a full final Hessian at the TS, about 25-30 h per job. With 3 running at a time, all 8 should take several days. Possible speed-up (not applied; it would change ts_opt.py): use the xTB Hessian or a reused guess Hessian in place of the DFT final one for the imaginary-mode check.

## PAUSED 22:23Z 15 Dec (budget cut; resume after Sun 20 Dec 12:00 UTC)
State at pause: SA1 and PA1 TS searches have converged (BN2 had NOT, it hit the 80-step limit; corrected 22 Dec) and each is building its final Hessian: SA1 row 68/69 (its result should land within minutes), PA1 39/75, BN2 23/84. Not started: PN1_shuttle, PA1/SA1/BN2/PN1_NH4. No result JSON had been checked yet.
The detached runner and its 25-min pusher were left running. If the container lives on, they will finish these jobs, push ts/<name>.json, and start the queued ones.
Resume steps:
1. If the container is still alive: check `ts/amm_*.json` and the scratchpad `events.log`, then relaunch one keep-awake: `watch.sh 7100` (run_in_background, timeout 7200000).
2. On a fresh container: clone, `bash setup.sh`, `git checkout ws6-barriers`, then copy `nova/acn/ckpt/<name>/` (ts_guess.xyz, ts_last.xyz, fdh_guess/, fdh_final/) into `nova/acn/work_tsopt/<name>/`. Fix the paths in `nova/acn/ckpt/ws6_scripts/*.sh` (scratchpad dir) and start `runner.sh` detached with setsid nohup. The fdh_final gradients are saved too, so a restart loses at most one gradient.
3. For each result: check dft_imag (exactly 1 imaginary mode) and compare dG_act with the >= 103-118 kJ/mol decay target. B3LYP likely reads 10-20 kJ/mol low.
4. In a shallow clone the upstream needs `git config --add remote.origin.fetch +refs/heads/ws6-barriers:refs/remotes/origin/ws6-barriers`.

## 22:31Z 15 Dec: container restarted, nothing is running
- The reboot at about 22:30Z killed the runner and all three jobs. Checkpoints on disk are intact.
- SA1_shuttle had finished its final Hessian (1 imaginary mode, lowest -457 cm-1) and died in the last free-energy step, so there is no JSON yet. On restart it reloads every saved gradient, re-converges from ts_last.xyz in a step or two, and reuses fdh_final. (WRONG claim, removed 22 Dec: a geometry shift between restarts is NOT negligible. See the 22 Dec correction.)
- PA1_shuttle final Hessian row 40/75, BN2_shuttle row 24/84. The other 5 jobs are not started.
- New `queue.sh` (in ckpt/ws6_scripts) replaces runner.sh. It runs the 8 barriers first, then the REACTIONS entries in barrier.py that have no result (NH4+, amidinium and uncatalysed ligation barriers) as extensions so the cores stay busy until 20 Dec. It retries once, then skips. It writes ~/WAKE when the queue is empty, after >3 failures in a row, or when disk is >90% full. It writes a heartbeat file that keepawake.py checks.
- NOT STARTED: auto mode blocked launching queue.sh detached. It needs the user's approval. To start it: `setsid nohup <scratchpad>/queue.sh >> <scratchpad>/queue.out 2>&1 < /dev/null &`
- 23:02Z: the user approved, and queue.sh is running detached. SA1/PA1/BN2 shuttle resumed; the 4th core runs the first extension (NH3+cyanamide_NH4) because PN1 (5.6 GB est.) doesn't fit beside three 3.5 GB jobs. The queue starts the remaining amm_* jobs in priority order as slots free up. A Haiku keep-awake subagent waits on ~/WAKE (or a stale queue heartbeat).
- 23:48Z: a second container restart (about 23:37Z) stopped the queue. SA1_shuttle finished before it (ts/amm_SA1_shuttle.json). Queue restarted: PA1, BN2 and PN1 shuttle are running (PN1 takes 5.6 GB, so 3 jobs fit). The PA1_NH4 and NH3+cyanamide_NH4 checkpoints will resume later.
- 04:45Z 16 Dec: false WAKE (keepawake read the heartbeat mid-rewrite). Fixed with a retry in keepawake.py. PA1_shuttle and NH3+cyanamide_NH4 are done; BN2_shuttle, PN1_shuttle and PA1_NH4 are running.
- 22 Dec 03:40Z: resumed after the weekly reset (container restarted). Queue restarted; BN2_shuttle, PN1_shuttle and PA1_NH4 are resuming from checkpoints. Done so far: SA1_shuttle, PA1_shuttle, NH3+cyanamide_NH4.

## 22 Dec 03:50Z: CORRECTION to earlier notes, and a bug fix in ts_opt.py
Two bugs, both fixed in ts_opt.py on this branch (any other container using the older file has them too):
1. After a restart, a half-done final Hessian was continued at a slightly different geometry. With a 1e-3 bohr step, a row whose + and - gradients straddle the restart is garbage. Now the x0 of saved gradients is checked, and the converged geometry (ts_conv.xyz) is reused exactly.
2. A TS search that hit 80 steps without converging was treated as converged. Now it continues from there with a fresh Hessian (up to 4 rounds, ts_roundN.xyz, fdh_rN/), then fails.
sync.sh now mirrors each gradient folder exactly, so a restore cannot mix geometries.

| job | dG_act (kJ/mol) | status |
|---|---|---|
| amm_SA1_shuttle | 252 | converged, 1 imaginary mode (-457). But the mode is mostly an H moving onto the leaving N, and that H is not the relay's (3.78 A away), so it is not the intended relay TS. Needs a path (IRC) check. |
| amm_PA1_shuttle | 200 | converged. The run reported 2 imaginary modes, caused by bug 1 in row 43. With that row rebuilt by symmetry: 1 mode (about -1048). Direct recompute running. dG_act does not use this Hessian. The mode is N attack plus H transfer to the relay; P-N is still 1.87 A, so it may be only the first of several steps. |
| NH3+cyanamide_NH4 | withdrawn (was 6) | search never converged; moved to *.unconverged1.json and requeued from its last geometry |
| amm_BN2_shuttle | none | not converged after 2 x 80 steps; continuing from a fresh Hessian (102 of 168 gradients kept) |

Both amm_ values are far above the 103-118 target, but they are one path each. The real decay barrier is the LOWEST path, so the NH4+ jobs matter before calling these links safe.
