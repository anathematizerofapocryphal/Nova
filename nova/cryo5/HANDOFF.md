# Container 5 handoff: how to resume

1. `bash setup.sh` in the repo root (xtb 6.7.1 + venv at the fixed scratchpad path), then
   `/tmp/claude-0/s/494505667444/scratchpad/venv/bin/pip install CoolProp` (needed only by analyze.py).
2. `git checkout ws5-cryo && cd nova/cryo5 && mkdir -p work && cp -r ckpt/. work/`: restores the restart
   files of the tasks that were running (MD pieces seg_k.rst/.trj/.json, packed boxes, cohesion frames).
3. Start `bash keeper.sh` as the one background task (run_in_background, timeout 7200000; relaunch when it ends). It relaunches `launch.sh` (all cores) whenever the queue is not
   running and pushes checkpoints every 30 min. Finished tasks have `res/<task>.json` and are skipped;
   SMD tasks resume per solvent from `res/smd_*.partial.json`.
4. When the queue is done: `python analyze.py` (writes tables.md), then finish RESULTS.md (solubility table,
   MD outcomes, reactivity, density/Peclet, works/fails/unknown per solvent).

Task order and status: see `run.log` and RESULTS.md. Not saved across machines: PySCF chkfiles (an
interrupted SCF restarts from scratch, about 10-30 min for a 4-mer) and xtb optimisations in progress.

## Engineered cold-liquid backbones (coordinator task, 15 Dec 11:20): decisions
- Queue: the new tasks (coh:ref x6, coh:eng x34, dim x90) go after rx and before the md seed-1 replicas. Reason: seed 1 only repeats seed 0, and this task was requested directly by the user.
- Designs (eng.py): methyl-capped 4-mers on 6 backbones x shells {SiMe3 (CH2SiMe3), fluoro (CH2CH2CF3, or OCH2CF3 on phosphazene), neopentyl}, at letter levels L4 (every unit has shell + letter) and L2 (2 letters, 2 shell/shell units; SiMe3 and fluoro only). Extra shells hypersilyl and C4F9-ethyl at L4 on siloxane and phosphazene. Intermediate letter fractions are interpolated linearly in E_coh and V between L4 and L2.
- Validation refs with known delta: C6F14, TMS, neopentane, PIB, PFPE, fluorosilicone. The literature search gave fluorosilicone 9.6 (cal/cm3)^0.5 = 19.6 MPa^0.5 (Gelest), i.e. fluorosilicone is NOT a low-delta shell.
- l12 from dimers: wB97M-V/def2-TZVP counterpoise on the best of 8 GFN2 dimer starts; l12 = 1 - e12/sqrt(e11 e22). Measured calibration points are scarce (two Haiku searches): CO2-CH4 PR kij 0.10 (Xu 2019), CO2-C2H6 0.126 (Xu 2019), N2-CO2 0.0015 (arXiv 0904.4795, vdW one-fluid), N2-CH4 0.031 (PC-SAFT, flagged). There is no measured data for fluoro/silyl groups with the cold solvents, so those l12 are DFT-only, calibrated on the four pairs above.
- 15 Dec 11:28: restarted the runner to pick up the new queue. A TERM'd xtb exits "cleanly", so a killed MD piece had been saved as complete with a short trajectory. md_segments now checks each piece's frame count on resume and when it saves, and drops short pieces. The two CO2 apbsapbs seed-0 runs restart from their last valid piece.
- Correction 12:15: the short CO2 apbsapbs pieces were xtb "MD is unstable, emergency exit" at 250 K, not the kill. md_segments now retries an unstable piece with the time step halved (down to 0.5 fs, hmass 1) and gives up after that. Both runs are retried when the runner next relaunches.
- 15 Dec 18:20: the smd tets failed with "No space left on device". Errored or killed PySCF runs had left 51 GB of DF scratch in /tmp. Fixes: TMPDIR=work/tmp (set in launch.sh); cleantmp.sh deletes scratch no process holds open, run at launch and every 15 min by keeper. An earlier OOM kill (11.7 GB RSS) came from SMD cavity matrices at ~100 atoms, so SMD on molecules over 40 atoms now uses lebedev_order 17 (110 points per atom) instead of 302. Runner restarted so the smd tets and aminoborane LiKNO3 runs retry.
- md aminoborane apbsapbs LiKNO3 seed 0: unstable in the first piece even at 0.5 fs (res/*.err kept as the outcome). Counted as 'fails/unknown' for molten salt, not retried again.

## PAUSED 15 Dec 22:25 (budget cut, coordinator): resume plan for a cold start
State: seed-0 MD 26/28 done (aminoborane apbsapbs LiKNO3 recorded as unstable); smd tets were running. The engineered-design
tasks (coh:ref x6, coh:eng x34, dim x90) come next in run.py's queue, after rx and before the md seed-1 replicas. They resume first after the reset.
Resume: setup.sh; pip install CoolProp; cp -r ckpt/. work/; ./launch.sh; start keeper.sh as the one Claude background task.
Design-task plan, still to write (analysis):
1. Refs (coh:ref): compare the proportional delta with exp for C6F14 12.1, TMS 12.4, neopentane 12.9, PIB 16.0, PFPE 12.5, fluorosilicone 19.6.
   If the rms is above ~1.5 or the F/Si refs are biased, refit (add a fluorine- or silyl-class factor), then apply.
2. l12: from res/dim_*.json, l12 = 1 - e12/sqrt(e11 e22), using DFT eps and GFN2 eps both. Calibrate with a linear map
   against CO2-CH4 0.10, CO2-C2H6 0.126, N2-CO2 ~0, N2-CH4 0.031 (PC-SAFT, flagged). Per design, effective l12 =
   volume-fraction-weighted group l12, with roles from the atom-map numbers in the ENG SMILES (1 backbone, 2 shell, 3 letter, 4 alkyl).
3. Designs: delta from the cluster fit. Interpolate E and V linearly between L4 and L2 for the 10-30 vol% letter fraction.
   chi for every liquid (N2 77, CH4 94/111, C2H6 94/184, CO2 220/250/280, Titan CH4/C2H6/N2 mixtures at delta 12-19), with
   chi_crit = 0.5(1+1/sqrt(r)) ** 2 for r = 4-mer, 20-mer and infinite. The pass margin must exceed 0.3-0.6.
4. Crystallisation flag: symmetric shell/shell units = higher risk, mixed atactic = low; crude ideal solubility with Walden dSfus.
   Letter burial: letter-atom SASA from iso_xyz in res/coh_eng_*.json vs the free residue; flag below 50%.
5. Output: a ranked top-3 table per liquid in tables.md and RESULTS.md, one line in nova/cellmodels/RESULTS.md on main,
   and a message to the coordinator of 5 lines or fewer.
Scheduled task trig_01ERe5xZ1DQh6MACf9fEfZEE (3-hourly check) was disabled for the pause: re-enable it on resume.
A detached push loop (pushloop.sh, nohup) keeps pushing results until the container is reclaimed.

## RESUMED 15 Dec 22:35 (coordinator: keep cores busy until Sun 20 Dec 12:00 UTC with almost no Claude turns)
- queue.sh (detached, setsid) supervises run.py, relaunching it when it stops; each relaunch is one retry pass, and a second failure writes res/<task>.skip.
  It pushes every 30 min (ckpt, tables.md, tables_eng.md) and writes ~/WAKE on: queue empty, 4 failures in a row, or disk > 90%.
  After fixing a WAKE cause: append "--- reset" to run.log, delete ~/WAKE, relaunch the Haiku keep-awake subagent.
- Queue order (run.py tasks()): coh:ref x6 -> coh:eng x34 interleaved with dim x90 -> leftovers of the original deliverable ->
  mdx (8-mer shell designs, 12 designs x CH4/N2/C2H6/CO2, explicit solvent, 400 ps) -> rx x15 -> md seed 1 x28 -> mdx seed 1 (CH4, N2).
  This is roughly 330 core-h, about 85 h on 4 cores.
- eng_analyze.py (run at every push) gives the scripted Tests 1-3: ref validation with class corrections, l12 calibration, design table
  with L2-L4 interpolation, top-3 per liquid incl. Titan mixtures, and mdx table. Final ranking prose: Sunday.
- Test 2(a): a Haiku subagent writes lit_l12.md. Keep-awake: a Haiku subagent loop (~11 h per launch); the 3-hourly scheduled task stays disabled.
- 22 Dec 03:37: resumed after the weekly reset. The container had been idle since 16 Dec 12:53 (keep-awake agent hit the usage limit, then the container was reclaimed). State at resume: refs 6/6, eng 11/34, dim 42/90. queue.sh relaunched, Haiku keep-awake restarted.

## 22 Dec 15:10: three errors found in the design screen, fixed; folding added (coordinator, main 9.1)
Withdrawn: every chi in tables_eng.md before this commit, including siloxane:SiMe3:L4 chi(N2) 0.31, and all l12 from res/dim_*.json.
1. dim energies were taken at GFN2 distances from 8 starts. N2-N2 came out unbound in DFT (-0.41 kJ/mol; +1.04 at +0.4 A), N2 reacted with P-N groups in
   GFN2, and ethane missed its best minimum (2.6 vs 4.1 kJ GFN2). The calibration was then nearly flat (slope 0.09) and gave CH4-C2H6 0.097; the measured value is about 0.
   Replaced by dim2 (40 starts, contact filter, rigid DFT distance scan, 55 pairs, now queued first), and by measured l12 for alkanes (gerg_l12.py, CoolProp reference mixture EOS).
   The old 16 unfinished dim tasks are dropped.
2. The silyl delta correction (-2.8, from TMS alone) was applied to every Si-containing backbone. PDMS, which is in the calibration, says backbones need none. Now shells only.
3. Solute delta at 298 K was compared with solvent delta at 77-250 K. Now scaled to the solvent temperature (g = 1.17 at 94 K; g^2, small-alkane-like, as the worst case).
Effect: the ranking flips. CH4 (111 K) and C2H6 (184 K) now pass, N2 and CO2 (220-250 K) fail. These choices were made after seeing the old results; the reasons are independent of
them, but until dim2 is in, the l12 of silyl/fluoro/polar groups is ASSUMED equal to isobutane's, and no design is called robust.
Folding (two_pop.py -> tables_fold.md): estimates only, group-additive delta, no explicit solvent, no competition with aggregation.
Folding MD is container 8's; not queued here.
- 22 Dec 15:05 (coordinator's suggested order): dim2 now runs solvent pairs, isobutane, then CH2OH (methanol), amide (acetamide), CH2CN and SiMe3 in CH4 and C2H6, then the rest (65 pairs).
  two_pop.py uses each group's own l12 and names its source; it reruns at every push. Methanol and acetamide were missing from the first dim2 list.
  Caution: their self-energies are hydrogen-bonded dimers, while the calibration set is alkanes, so their DFT-calibrated l12 is an extrapolation.
- NEXT, only if the CH4 111 K / C2H6 184 K two-population designs still pass with those l12: aggregation test, two chains against one, explicit solvent.
- 22 Dec 18:30: (1) dim2 checked against measured l12: r2 0.17 over 6 pairs, leave-one-out rms 0.05, so NOT predictive. Non-alkyl groups keep isobutane's measured l12 ("assumed").
  Only 7 dim2 pairs stay at the front (polar self-pairs and calibration), the rest run last. (2) The dim2 contact filter rejected hydrogen bonds: methanol dimer 8.6 kJ/mol
  instead of about 20 (GFN2). Fixed; MeOH:MeOH and AcNH2:AcNH2 redone. (3) All SiMe3 mdx jobs would have crashed (3D embedding failed); fixed, all 12 designs embed and
  siloxane:SiMe3 in CH4 runs. (4) An offer of container 10's cores was cancelled the same evening (the user wants
  them free for the new coordinator); the CH4/C2H6 mdx jobs stay in this queue, about 1.5 h each per core in CH4. They could be moved to idle cores if the coordinator wants.
  (5) l12 for polar/silyl/fluoro groups now has to come from measured gas solubilities (Henry constants); a literature search is running -> lit_henry.md.
- 22 Dec 18:40, measured solubilities (lit_henry.md, IUPAC; henry_l12.py): methane l12 is +0.049 with a methylsiloxane and +0.055 with a perfluoroalkane (each about +-0.035), against
  0.00-0.02 assumed before. This weakens the silicon- and fluorine-shelled designs. Provisional verdicts now: C2H6 184 K passes with NEOPENTYL (all-carbon) shells; CH4 111 K is
  marginal; CH4 94 K has one marginal design (phosphinoborane:nPe), the others fail; N2 and CO2 220-250 K fail. SiMe3 is no longer the preferred shell.
  Read with care: phosphinoborane tops the lists partly because its backbone l12 is still ASSUMED (isobutane) while Si backbones now carry the measured analog. Ethane uses methane's values.
  Folding on paper (needs both bill and solubility): neopentyl shell with CH2OH in CH4 111 K, amide in C2H6 184 K. No longer in CH4 94 K. This replaces the message sent to C0 at 15:00.
  Polar groups: methane in methanol / N-methylformamide gives l12 about -0.33 (methane dissolves far better than the delta picture says). That is not the same as a lone polar
  group in methane, which loses its hydrogen bonds, so it is not used; but it shows that delta-based burial energies for OH and amide could be off by several fold.
  Missing: measured alcohol, nitrile or amide solubility in light alkanes, and any ethane, N2 or CO2 data for silyl/fluoro liquids.
