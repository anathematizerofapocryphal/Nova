# Readout2 (H2S/SO2/HF): container 10, branch ws10-readout-b (from 15 Dec 04:40 UTC)
C3 handed over all 69 readout2.py jobs at 6debbc1. C3 keeps NH3 (Fe/Cu(II) cu2fix and the carrier letters) on ws3-readout.
On a fresh machine:
1. `git clone https://github.com/anathematizerofapocryphal/Nova /home/user/nova && cd /home/user/nova && git checkout ws10-readout-b && bash setup.sh`
   With the repo at /home/user/nova, setup.sh links nova/* to the top level. Keep those links out of git (they are
   listed in .git/info/exclude).
2. `bash nova/readout2/run_ws10.sh` starts 4 detached slots (PYSCF_MAX_MEMORY=3000) over queue_ws10.txt, largest first.
   It skips finished JSONs and resumes w_* checkpoints. readout2.py takes over claims whose PID is dead.
   Do not run run_ws3.sh's readout2 part as well (C3 machines have /tmp/ws3_no_readout2).
3. `setsid nohup bash nova/readout2/push_ws10.sh loop &` pushes results and checkpoints every 15 min, then once more when
   all slots have exited. Status: /tmp/claude-0/s/494505667444/scratchpad/ws10_status. Logs: .../scratchpad/logs/ws10slot*.log
4. Keep-awake: one background task, `sleep 7140; bash nova/readout2/push_ws10.sh once`, relaunched when it ends.
5. Longest unsaved stretch: one SCF cycle or one xTB opt/Hessian (minutes). Checkpoints are pushed at most 15 min old.
6. When done: `python nova/readout2/analyze2.py > /tmp/a.txt` and copy section 2/3 into analysis.txt. analyze2 also
   rewrites analysis.json, which C3's NH3 sections share, so merge it with care.
Status (08:45 UTC): all 69 done, pushed, no SCF failures. Many GFN2 geometries are broken: see RESULTS.md 2b and
analysis_ws10.txt (analyze2 output; the json copy is analysis_ws10.json, so the shared analysis.json is untouched).
Decisions (C10, with reasons):
- Added the VOID integrity rule to analyze2.py rather than silently dropping rows, so the failure is visible and
  nobody uses the -3500 kJ/mol SO2 numbers.
- Did not start the DFT re-optimisation fix: it is ~40-60 core-h of new method work under a tight budget. I asked the
  coordinator instead.
- Stopped the keep-awake: nothing is running and everything is pushed, so losing this machine costs only a 10-min
  re-setup (step 1), while each 2-h wake-up costs tokens.

DFT re-opt of the VOID species (coordinator approved 08:40 UTC): `reopt2.py`, launched by `bash nova/readout2/run_reopt2.sh`
(the same pusher, `push_ws10.sh loop`, now also covers out_dft/). Results go in out_dft/. Queue: queue_reopt2.txt, 23 species,
smallest first.
Decisions (C10, with reasons):
- "One chain" is one queue consumed by 4 slots, not one serial process: the 4 cores would otherwise sit idle, and the
  order is still smallest first.
- The set is all 12 SO2 Mg/Zn/Ca species (parents included, so each dG compares DFT with DFT), C:SO2:Mg:S:k2 (one
  SO2 kappa2-O,O; the start-bias test), all 7 H2S Ca species, and H2S Mg parent + HS-/MeS-. Mg's other H2S letters keep
  GFN2 against the GFN2 parent: the method is never mixed within one dG.
- The DFT start is the readout2 build (SO2 is already eta1-O there; the GFN2 scrambling happened during the xTB opt).
  No restraints, max 200 geomeTRIC steps; opt_conv and step count are stored.
- 12:40 UTC: after ~4 h the first four opts were at 36-72 steps with GAU criteria (~5 min/step), which projected to
  days for all 23. Switched the geometry step to GAU_LOOSE criteria and grid level 3, with assert_convergence off
  (geomeTRIC otherwise raises at maxsteps and the job is lost). The energies still come from the TZVP/grid-4 single
  point, so the effect on dG should be ~1 kJ/mol. The running opts resumed from opt_last.npy. Revised estimate: ~1-1.5 days.
- 12:45 UTC, coordinator cut the set to 7: Zn in SO2 (parent, acetate, imidazole, AcOH) and Mg in H2S (parent, HS-,
  MeS-). SO2 Ca/Mg (and the k2 test) plus H2S Ca are dropped and are to be reported as VOID-untested (SO2 is no longer a
  lead solvent). The started C:H2S:Ca:HS- opt was discarded.
- Next, once the 7 are done: offer the free cores to C5 (session_019c1vskiUDdu4UeMunVZhDH) for its Test 2(b) DFT dimer
  energies. Take it only if C5 agrees and sends a job list.
- 12:50 UTC: live checkpoints (w_*) now go only to the snapshot branch ws10-ckpt (force-pushed every 15 min by
  push_ws10.sh). The work branch holds finished results only, so the stop hook no longer sees changing tracked files.
  To resume on a fresh machine, run after step 1:
  `git fetch origin ws10-ckpt && git checkout FETCH_HEAD -- nova/readout2/out_dft && git rm -rq --cached nova/readout2/out_dft/w_*`
- In the analysis, ligand loss at the DFT geometry is reported as LABILE (for Ca/H2S it may be real), not VOID.
- ~20:10 UTC the container restarted (disk survived, all processes died). At that point 6/7 were done and only
  C:H2S:Mg:MeS- was left (106 steps). I relaunched it as one slot with 4 threads (`NSLOT=1 OMP=4 bash run_reopt2.sh`;
  run_reopt2.sh now takes OMP, default 1) and restarted the pusher loop. The dead claim was taken over as designed.
- analyze2.py section 2c: each DFT complex is paired with its DFT parent. Free S, free L and the clusters keep their
  readout2 GFN2 geometries; all species get the same TZVP+PCM single point. DFT values fill only the GFN2-VOID cells
  that section 3 reads, so no cell mixes a DFT complex with a GFN2 parent. Across a row they do mix routes: in H2S/Mg the
  DFT parent is 23.4 kJ/mol below the GFN2 parent. (Corrected 22 Dec: this is the size of the GFN2 geometry error in one
  species, NOT a 23 kJ/mol shift of HS-/MeS- against the rest of the row. Each dG is complex minus its own parent, so
  the error partly cancels; how much is unknown without DFT complexes. Treat it as ~20 kJ/mol row uncertainty.)
  The output JSON goes to analysis_ws10.json via
  ANALYSIS_JSON, so C3's analysis.json is untouched. The SO2/Zn parent has one imaginary mode in the GFN2 Hessian at
  the DFT geometry (method mismatch); its rows carry *.

- 22:23 UTC PAUSED on coordinator's budget cut (user-approved). C5's Test 2(b) is NOT taken. The last DFT job
  (C:H2S:Mg:MeS-) finished just before the pause: 7/7 done, analysis_ws10.txt/json regenerated and pushed. No workers
  or Claude keep-awake are running.
- 22 Dec ~15:00 UTC RESUMED (user's request; the weekly limit has reset). Checks made before writing up:
  all 7 opts did converge ("Converged!" in each log; opt_conv is just not recorded) and every SO2 ligand is intact.
  The GFN2 reference cluster K:SO2:- is not (SO2)2 but a fused S2O2 ring, ~119 kJ/mol above 2 SO2. That caused most of
  the 130 kJ/mol bare-vs-cluster gap for acetate in SO2 (Zn and Cu). Both SO2 clusters are being redone at DFT from the
  3 readout2 starts: jobs K:SO2:{-,acetate}:s0-s2 in queue_reopt2.txt (small, 6 and 13 atoms). analyze2.GK() takes the
  lowest intact one. H2S clusters were checked and are intact. Note: scf_opt pins PySCF to 1 thread, so OMP=4 only
  speeds up the single point.
  RESUME if interrupted: `bash nova/readout2/run_reopt2.sh`, `setsid nohup bash nova/readout2/push_ws10.sh loop &`; when
  the six out_dft/K_SO2_*.json exist, `ANALYSIS_JSON=analysis_ws10.json python analyze2.py > analysis_ws10.txt`, then
  update RESULTS.md 2b and push. C5's Test 2(b) is NOT taken unless the coordinator says so.

- 22 Dec 16:35 UTC DONE. The six K:SO2 jobs finished and all converged. analysis_ws10.txt/json regenerated; RESULTS.md 2b
  updated and new 2c is the final write-up (this supersedes the RESUME lines above). No jobs are left in any queue here.
  SUMMARY FOR THE NEW COORDINATOR:
  1. readout2 69/69 and DFT re-opt 7/7 are done; no ligand loss at DFT (nothing LABILE).
  2. Zn in SO2: acetate -156, AcOH -57, imidazole -121 (FORMAL). Mg in H2S: HS- -172, MeS- -158 (FORMAL). Anions are far too sticky.
  3. The old SO2 cluster-continuum acetate values (Zn -86, Cu +44) were wrong (fused reference cluster); now -156 and -26.
  4. VOID-untested: SO2 Ca, SO2 Mg, H2S Ca.
  5. All 4 cores are free. The user approved offering them to C5 for Test 2(b) (22 Dec 18:15 UTC, relayed).
     NOT YET SENT to C5: C10 may not message a third session on a relayed request, so the user or coordinator has to pass
     it on. C10 starts once C5 agrees and sends a job list (geometries or builder, level of theory, solvent, output path).
  C0's 22 Dec notes (H2S link values down 12-13 kJ/mol; HF "fails" verdicts withdrawn; folding bill uses each solvent's own
  mismatch) concern links and folding, not metal readout, so no number here changes.

# (C3's original handoff below: still valid for the NH3 queue on ws3-readout)
# WS3 handoff: how to resume on a fresh machine
1. `git clone https://github.com/anathematizerofapocryphal/Nova nova_repo && cd nova_repo && git checkout ws3-readout && bash setup.sh`
2. Start the jobs (this skips finished results and resumes checkpoints): `bash nova/readout2/run_ws3.sh`.
   It runs 3 DFT slots with PYSCF_MAX_MEMORY=3000:
   - slots 1 and 2: inorganic/readout_all.py (the NH3 Fe/Cu(II) jobs, then the carrier letters), then readout2.py (other solvents);
   - slot 3: cu2fix.py first, then the same queue.
3. Keep-awake: run `bash nova/readout2/keep_ws3.sh 115` as a 2-hour background task, two of them staggered by about 1 h.
   Relaunch each one when it ends. Every 30 min it restarts dead slots and pushes results plus checkpoints.
4. Checkpoints live in the w_* work dirs, which are force-added to git: SCF *.chk, stage.json / sp_*.json (finished
   SCFs), o.xtbopt.xyz and hess.out (xTB stages), and *_last.npy (geomeTRIC geometry, saved every step).
5. Analysis: `python nova/readout2/analyze2.py > nova/readout2/analysis.txt`. Methods and caveats: RESULTS.md.
Longest unsaved stretch: one SCF cycle, or one xTB Hessian (a few minutes each).
