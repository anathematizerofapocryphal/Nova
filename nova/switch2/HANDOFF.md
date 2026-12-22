# WS4 (switch2) handoff: how to resume on a fresh machine
1. `git clone https://github.com/anathematizerofapocryphal/Nova nova_repo && cd nova_repo && git checkout ws4-switch && bash setup.sh`
2. `cd nova/switch2 && (setsid nohup ./run.sh > /dev/null 2>&1 &)`. This starts 3 DFT workers and 1 xTB worker,
   with PYSCF_MAX_MEMORY=3000, and skips everything already finished.
3. Checkpoints are pushed every 30 min, so in-progress work resumes from them:
   - `chk/*.chk`: PySCF chkfiles, reread with init_guess='chk'.
   - `chk/*.part.json`: finished SCF energies.
   - `proton/*_w*/`: res.json per xTB start, s0.xyz, o.xtbopt.log.
   - `proton/*.prep.json`: the best xTB geometry.
4. Results go to `proton/*.json`, `cu/`, `edata/`. Then run `python acidswitch.py report`,
   `python energy.py report` and `python carbamate.py report`.
5. Still to do after the queues: ts_opt barriers for the 2 best currencies (use the checkpointed nova/acn/ts_opt.py
   from main, commit 7be06d7), then fill in RESULTS.md. Keep two 2-hour keep-awake background tasks running, offset by about 1 h.

- 15 Dec 04:35 (coordinator token rule): ONE keep-awake only (`sleep 7140; cd /home/user/nova_repo && git add nova/switch2 && git commit -qm checkpoint >/dev/null; git push -q origin ws4-switch`, bg, timeout 7200000). push_ckpt.sh runs detached: `(setsid nohup ./push_ckpt.sh >> logs/push.log 2>&1 &)`.
- 04:36: proton/*.json is gitignored and force-added by push_ckpt.sh, so each new result no longer triggers the stop hook (fewer wake-ups).
- 15 Dec 05:20: all queues done; RESULTS.md filled. Calibration failed -> relative scheme (DNA/PhNO2 + H0); H2SO4 judged unreliable. IM2/PP3 barriers running in tsopt/ (detached, auto-retry). Mg/H2SO4 species rerun (disk-full failure). Incident: my /tmp cleanup removed /tmp; venv rebuilt with setup.sh, /tmp/code-sign restored from /root/.claude/environment-manager. Never use find /tmp -name "tmp*" without -mindepth 1.
- 15 Dec 15:15: tsopt/hesshelp.py (3rd DFT process) fills the TS jobs' finite-difference Hessian rows from the end; relaunch it detached with the tsrun jobs after a restart.

## PAUSED 15 Dec 22:25 UTC (budget cut; resume after Sun 20 Dec 12:00 UTC)
State: tasks 1, 2 (energies) and carbamate are done and in RESULTS.md. Still open: DFT barriers IM2/PP3 (finite-difference
Hessian of the TS guess about 60-75% done, checkpoints in tsopt/work_tsopt/*/fdh_guess/*.npy, pushed). Detached workers
were left running and stop when the container is reclaimed.
Resume (fresh container):
1. git clone ... && cd Nova && git checkout ws4-switch && bash setup.sh   (venv + xtb in the scratchpad path)
2. cd nova/switch2; E='. /tmp/claude-0/s/494505667444/scratchpad/venv/bin/activate; export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYSCF_MAX_MEMORY=3000; ulimit -s unlimited'
3. cd tsopt; for n in IM2_MeNH2_shuttle PP3_MeNH2_shuttle; do (setsid nohup bash -c "$E; until python tsrun.py $n; do sleep 60; done" >> ../logs/ts_$n.log 2>&1 &); done
   (setsid nohup bash -c "$E; python hesshelp.py" >> ../logs/hesshelp.log 2>&1 &); cd ..; (setsid nohup ./push_ckpt.sh >> logs/push.log 2>&1 &)
4. One keep-awake (sleep 7140 + commit/push). When tsopt/ts/*.json both exist: add the barriers to RESULTS.md section 3,
   finalise the recommendation, write the 10-line summary, then report "Container 4: all done".
Note: the "Container 4 keeper" scheduled task (trig_01EnWsTQa7922bWWFbceiPPY) still fires every 3 h; I left it alone.

## RESUMED 15 Dec 22:50 UTC: queue.sh runs everything until Sun 20 Dec 12:00 UTC
`(setsid nohup ./queue.sh >> logs/queue.log 2>&1 &)` runs 8 TS jobs (tsopt/tsrun.py, in order of value): IM2, PP3, SS1,
C1 in liquid CO2 (MeNH2 relay), IM4, PP4, C1 in NH3, IM2 direct. 3 DFT slots; retries once, then skips; then one
Hessian helper. It restarts push_ckpt.sh if dead and writes ~/WAKE on queue empty / >3 fails in a row / disk >90%.
After a container restart, just rerun queue.sh: every job resumes from its checkpoints. Done jobs: tsopt/ts/*.json, logs/queue.log.
barrier.py copy has 3 small extensions: thiol nucleophile, S-S distance 2.05, kind "co2".
- 22 Dec 03:40: resumed after the weekly reset. Found that the root .gitignore (work*/) had kept tsopt/work_tsopt checkpoints out of every push; push_ckpt.sh now force-adds them (*.npy/xyz/txt/json <50 MB). Queue relaunched; IM2 is in its final TS Hessian, SS1 Hessian guess 36/78.
- **22 Dec 04:00, correction.** The 03:40 line "IM2 is in its final TS Hessian" was wrong: the IM2 search had stopped at the 80-step limit,
  NOT converged (old ts_opt.py accepted that as converged). No barrier was ever reported from it. tsopt/ts_opt.py is now main's fixed version (7fc0182).
  - IM2: its 14 "final" gradients were all made at the step-80 geometry (x0 matches ts_last to 1e-6 bohr, one uninterrupted run), kept as fdh_r1; round 1 continues with a fresh Hessian.
  - PP3: 31 steps, trust radius collapsed on a Hessian from 0.9 bohr away; restarted as round 1 with a fresh Hessian (own decision).
  - SS1: guess was junk (reactant complex already dissociated, S-S 5.5 A); moved to work_tsopt/SS1_MeSH_shuttle_badguess, restarted from seed 7.
  - tsrun.py now requires all intended bonds in the scan's reactant and product before DFT starts. The other 5 jobs pass (seed 3).
  - Caveat: IM2 fails that product check (N-S 2.60 A in the xTB product), and both IM2/PP3 guess Hessians had 8 and 11 imaginary modes.
    Before using either barrier, check one imaginary mode AND that the mode connects reactant and product.
- **22 Dec 05:00, connectivity check** (main's conncheck.py plus my own check that includes H and the relay; geometries in use only):
  - IM2, PP3, SS1: all spectator bonds intact, no extra contacts. conncheck's FAILs are the intended breaking S-N/P-N bond, and for PP3 "lost N2-C11",
    which is a clash contact between two separate molecules in r0.xyz, not a bond (r0 is not a clean reference; use the RDKit bond list).
  - PP3: its ts_guess equals step 8 of a path with sound reactant and product. xTB reruns are not reproducible (a later rerun gave a wrong product).
  - IM2: none of 8 seeds gives the intended product in xTB (reason: see the 05:10 entry; "N-S stays ~2.6 A" was true of seed 3 only). The DFT geometry is intact (N-S 2.02, S-N 2.28 A), so it keeps running,
    but its barrier counts only if the converged TS has one imaginary mode and relaxing along it, both ways, gives the reactant and MeNHSO2NHMe + imidazole.
    Same test for PP3, SS1 and the rest before anything goes into RESULTS.md.
- **22 Dec 05:10, IM2 product end diagnosed** (tsopt/prodtest.py, endtest.py; xTB only). The reaction is well-posed:
  - The product template is right and the product is bound: embedded directly, MeNHSO2NHMe + imidazole + NH3 relaxes intact from 4/4 seeds (new N-S 1.65-1.67 A).
    The no-relay version of the same reaction also reaches it from the scan.
  - The fault is soft_scan's product step (pulls N-S from 2.9 to 1.66 A and both protons at once). Seeds 5, 11, 13, 17, 23 are already scrambled in the
    REACTANT step; 3, 7, 19 have a sound reactant and scramble in the product step (N-O insertion, methyl loss, N-N bond).
  - The running DFT search is not affected: intact molecule, N-S 2.02 / S-N(im) 2.28 A.
  - Limits of ANY barrier from this set-up: a single-NH3 cyclic relay forces attack from the side (N-S-N(im) about 76 deg in the DFT geometry), not in line with the
    leaving group. So it is an upper bound: a low value shows the link is labile, a high one does NOT show it is stable. The same holds for PP3 and the other substitutions.
  - It is also the barrier for MeNH2. The lifetime in liquid NH3 needs attack by NH3 itself (solvent, about 35 M): jobs IM2/PP3 + NH3 are not set up yet.
- **22 Dec 05:20, NH3-attack jobs (approved by the coordinator to go ahead of IM4/PP4), in preparation, NOT in queue.sh yet.**
  - tsrun.py has IM2_NH3_shuttle, PP3_NH3_shuttle (one NH3 relay, 25/27 atoms) and *_shuttle2 (two-NH3 relay, 29/31 atoms, about the size of the MeNH2 jobs (28/30), so affordable).
  - ~~Root cause: embed keeps fragments apart only from fragment 0, so relay and electrophile can overlap.~~ WRONG (C6 asked, then measured 22 Dec 05:18,
    IM2/PP3/SS1 with MeNH2/MeSH, 8 seeds each): every clash (<1.3 x covalent sum, 12 of 24 starts) is nucleophile-electrophile (0-1); relay-electrophile never (min 2.21).
    embed spaces fragment CENTRES and ignores their size (C6). Clashes are not the whole story: IM2 seeds 5, 11, 13 start clean and still scramble,
    seeds 3 and 19 clash and keep a sound reactant. The old scan also left the spectator bonds unrestrained. C6's soft_scan handles both.
  - tsopt/tsguess.py replaces soft_scan for these: clash-free placement of both ends, xTB path finder, geomeTRIC TS search in xTB (ALPB acetonitrile),
    accepted only with one imaginary mode that relaxes to the right reactant AND product. Results: work_guess/*/res.json, `python guessreport.py`.
  - To do for shuttle2 in ts_opt: Gsep must use 2 x G_solvent("NH3") (cat_G would treat "N.N" as one species at 1 M).
  - A two-NH3 relay still gives an upper bound, not a floor: any single TS only bounds the lowest barrier from above.
- **22 Dec 05:12, NH3-attack jobs RUNNING** (supersedes the 05:20 entry; tsguess.py dropped, it never produced a validated TS).
  - tsopt/ts_opt.py = C6's version (origin/ws6-barriers f3825777; not on main yet). xTB test on 7 of my reactions: 7/7 pass on the first try, incl. IM2,
    where 0 of 8 seeds passed with the old scan. My own bond check/seed loop in tsrun.py is removed.
  - Queue order: IM2+NH3, PP3+NH3, then both with two NH3, then the MeNH2 jobs (paused, checkpoints kept), SS1, C1 in CO2, IM4, PP4, C1 in NH3, IM2 direct.
  - Fixed: analyze.G_solvent("NH3") returned None here (my own RUN.DATA redirect to edata hid it; the files ARE in git, other containers are fine), so every job with NH3 would have crashed at the final step.
    tsrun.py now computes it from edata; `cd tsopt; python gsepcheck.py` checks all queued jobs (12/12 ok).
  - Two-NH3 relay: Gsep = 2 x G_solvent(NH3).
  - Still by hand after convergence: exactly one imaginary mode, and relaxing along it both ways gives reactant and product. ts_opt records the mode count but does not enforce it.
- **22 Dec 05:25:** tsopt/ts_opt.py updated to C6's 5f98b02 (agreed shared version, C6 owns it): GFN2 Hessian to start round 0 (seconds instead of hours),
  reference energies checked before any DFT, and a verdict in the result json (one imaginary mode + downhill run back to the reactant).
  NH3 jobs restarted with it; the few DFT guess gradients are in work_tsopt/*/unused_fdh_guess. "valid" does not require the product on the other side: read the verdict.

### STATE FOR THE NEW COORDINATOR, 22 Dec 14:55 UTC
- **No barrier is finished.** Running (3 DFT slots): IM2 + NH3, PP3 + NH3, IM2 + NH3 with a two-NH3 relay. Next: PP3 with the two-NH3 relay, then the
  MeNH2 jobs (IM2, PP3; paused, checkpoints kept), SS1, C1 in CO2, IM4, PP4, C1 in NH3, IM2 direct.
- All three hit the 80-step limit of round 0 (GFN2 start Hessian) without converging; molecules and H path still as intended. Round 1 = fresh DFT Hessian at
  the last geometry: 20 of 150 (IM2), 11 of 162 (PP3), 0 of 174 (IM2, two relays) gradients at 14:46, 7-9 min each before the warm start below.
  So roughly 12-26 h per Hessian, then more search steps and a final Hessian. PP3 was still sliding downhill (about -1 mEh/step), so it is the least settled.
- **Which lifetime: decided, not open.** The old MeNH2-at-1-M jobs give the useful reaction. The running NH3 jobs give loss to the solvent: nucleophile and
  relay NH3 are referenced to PURE LIQUID NH3 (activity 1, vapour-pressure convention, C6's agreed set), so the rate is per molecule in liquid NH3.
  Do NOT multiply by 35 again. (The result key "k_240K_per_s_at_1M" refers to the 1 M solute only.)
- Reading them: each TS is an upper bound on the barrier, so its half-life is the LONGEST the currency can last, never proof that it lasts.
- tsopt/ts_opt.py = main bf057ab4 since 14:55 (was 5f98b02): warm-started Hessian gradients, guess-mode check, and a bad TS is stored as NOT_A_BARRIER.
- Nothing is waiting on the coordinator or the user.
- **Can a reset destroy a 12-26 h Hessian? No.** Every gradient (7-9 min) is written to disk as it finishes, for the search Hessians AND the final one (same
  fd_hess, folder fdh_final), and the search saves every step. Shown 22 Dec 14:48: jobs killed and restarted, 20 and 11 gradients kept, resumed at the next row.
  Worst case: about 10 min per job if the disk survives, about 30-40 min if the container is lost (push_ckpt.sh pushes every 30 min).
  The jobs do not restart by themselves after a container reset: relaunch queue.sh and push_ckpt.sh.
- **How to tell from outside that this container has stopped:** ws4-switch gets a "results + checkpoints" commit every 30 min while the jobs run.
  No commit for over an hour = message Container 4 to relaunch.
- Hessian progress 22 Dec 19:51 (about 5 h on the new script): IM2 71/150, PP3 56/162, IM2 two relays 38/174. At the measured 6-8 min per gradient they
  finish about 04:00, 08:00 and 15:00 UTC on 23 Dec; then more search steps and a final Hessian each. No barrier yet.
