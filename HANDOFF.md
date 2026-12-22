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
| amm_PA1_shuttle | 200 | converged. The run reported 2 imaginary modes, caused by bug 1 in row 43. With that row rebuilt by symmetry: 1 mode (about -1048). Direct recompute running. dG_act does not use this Hessian. The mode is N attack plus H transfer to the relay; P-N is still 1.87 A, so it looked like a possible first step; the 05:30Z downhill check shows it goes straight to product. |
| NH3+cyanamide_NH4 | withdrawn (was 6) | search never converged; moved to *.unconverged1.json and requeued from its last geometry |
| amm_BN2_shuttle | none | not converged after 2 x 80 steps; continuing from a fresh Hessian (102 of 168 gradients kept) |

Both amm_ values are far above the 103-118 target, but they are one path each. The real decay barrier is the LOWEST path, so the NH4+ jobs matter before calling these links safe.

## 22 Dec 04:40Z: reorder, and a review of HANDOFF_DETAILED 1.1b (reversibility screen)
Queue order is now PN1_shuttle, PN1_NH4, BN2_shuttle, PA1_NH4, SA1_NH4, BN2_NH4, then the extensions. PA1_NH4 was paused at row 50/78 (checkpointed). translation/linkchem2.py is cross-checking PN1's +51.6 (3-P chain cut, plus the product's tautomer); PN1_NH4 starts when it ends.
PA1_shuttle recheck done: 1 imaginary mode (-1048). The TS is confirmed as a saddle.

Review of the screen. The algebra is right, but it holds only if ligation and decay follow the SAME path with the SAME catalysis. Problems:
1. **BN0 and BN1 have the wrong sign.** linkchem.py writes both as FORMATION reactions (BN0 = MeNH2 loading onto H3N-BH3, BN1 = dehydrocoupling that releases H2). Negative means they form downhill, so "RULED OUT" does not follow. The B-N chain is made by dehydrocoupling, not by the reverse of BN2, so the screen does not apply to BN2 either.
2. **Catalysis.** copycycle.py's ligation limit (<= 74) is for a CATALYSED ligation; decay is the uncatalysed background along the rest of the strand. A copier acting only at the growing end speeds up the reverse there, not at every link. Then the thermodynamic condition is only that extension runs downhill: dG(solvolysis, neat) > -RT ln(0.01) = 9.2 kJ/mol at 10 mM monomer, not 43.6. PA1 (+5.0), SA1 (+6.1) and BN2 (+8.1, if made by condensation) miss that by 1-4 kJ/mol, which is within DFT error. So they need a little activation or more monomer, not necessarily IM2.
3. **Activated monomers.** Ligation is then not the reverse of solvolysis, so "gap - dG" is not the drive required, and the "beyond every currency" rule-outs (HF list included) do not follow from it.
4. **The DNA check fails, it does not validate.** It needs 76 and biology supplies about 64, so by its own rule the screen rejects DNA.
5. Separate: translation/NOTES.md gives BN0 as -21 in neat NH3. NH3 is a PRODUCT there, so the correction is +7.1, giving -7.0. (BN0 loading is still downhill.)
What stands: if the same (or no) catalysis acts on both directions, PA1/SA1/BN2 condensation fails and PN1 passes. PN1 first is a good call either way.
- 04:43Z: the coordinator retracted the 1.1b rule-outs (main a554af00). PA1_NH4 is unpaused and now runs beside PN1_shuttle, BN2_shuttle and linkchem2. PN1_NH4 is next, once PA1_NH4 or BN2_shuttle finishes (memory).

## 22 Dec 04:55Z: third ts_opt.py bug (guess geometries), checked and fixed
soft_scan never checked that the molecules stayed intact, and embed() could place fragments on top of each other. All-atom check (ckpt/ws6_scripts/hcheck.py, H included):

| job | verdict |
|---|---|
| amm_PA1_shuttle (200) | PASS: intended molecule and intended H path |
| amm_SA1 (252) | right molecule and S-N cleavage, but the H comes from the sulfamide's own N-H. Renamed ts/amm_SA1_ownH.json, upper bound only. The relay path (amm_SA1_shuttle) is requeued. |
| amm_PN1_shuttle | INVALID start: NH3 embedded on top of a methyl, P-N chain rearranged. Rerunning. |
| amm_BN2_shuttle | INVALID: attacking N 3.9 A from B. Requeued. |
| NH3+cyanamide_NH4 | INVALID: complex came apart. Requeued. |
| amm_PA1_NH4 | right molecule; the acid H goes via P=O. Still running. |
| older network barriers (8 files without dft_imag) | UNVERIFIABLE: no geometry and no final mode count saved |

Fix: clash-free placement; all unchanged bonds restrained; any wrong geometry rejected in the scan and again after the TS search (path_check, stored as "path" in the JSON). Bad runs are in work_tsopt_bad/ (not in git).
Acid (NH4+) jobs were also set up wrongly: NH4+ was made to accept a proton while donating one, which only swaps protons with NH3. Now it only donates to the leaving N.
amm_SA1_NH4: xTB finds no maximum on the scan (energy rises to the end), so it will fail and be skipped; it needs a different guess.
Early sign, low confidence: the xTB scan maximum for PN1_NH4 is only about 9 kcal/mol (gas-phase xTB, no solvent), against 88 for PN1 with the NH3 relay. PN1 may be weak to acid, so PN1_NH4 matters as much as PN1_shuttle.
- 04:58Z: the coordinator asked for the new ts_opt.py on main. Auto mode blocked that push; waiting for the user's approval. Main still has the old soft_scan (its two-bug fix is there). End-to-end test of ts_dft (NH3 inversion, HF/STO-3G) passed: unconverged rounds continue, restart gives the same geometry, moved geometry sets old gradients aside.
- 04:57Z: PN1_NH4 now runs beside PN1_shuttle, as the coordinator asked. PA1_NH4 is paused (checkpointed) and resumes when the linkchem2 cross-check ends. Report PN1_shuttle and PN1_NH4 together. Push to main still waits for the user.
- 05:12Z: checked every fragment pair (ws6_scripts/pairs.py). Old embed() overlaps only in PN1, pair 0-1; it spaces fragment centres and ignores size. New place(): closest contact 1.76x covalent over all reactions, 3 seeds. BN2 started clean, so its failure came later. Asked C4 to test SS1/IM2 with it before we name one shared fix.
- 05:15Z: PN1 thermochemistry cross-check done (translation/linkchem2.json). Ammonolysis dG at 240 K in neat NH3: 2-P chain +51.6 as before, 3-P chain (inner link) +72.3. But the product has a more stable tautomer (HN=PMe2-NHMe, 10.9 lower), so the numbers to use are **+40.7 (2-P) and +61.4 (3-P)**. PN1 still resists NH3 at equilibrium. The 21 kJ/mol gap between the two models is large, so treat it as a range of about 41-61 (one GFN2 conformer per species). It says nothing about the barrier.
- 05:20Z: speed-up. PN1 gradients take about 11 min each, so its first DFT Hessian alone would have taken about 40 h. The first round of a TS search now starts from a GFN2 Hessian (seconds; tested against 4 DFT Hessians, see xtb_hess in ts_opt.py). Later rounds and the final 1-imaginary-mode check still use the full DFT Hessian. Testing density reuse between gradients to shorten those (extra_job.py). PA1_NH4 resumes after that test.
- 05:25Z: tautomer batch (translation/tautomers.py) over all species of linkchem.py and solvolysis/reactions.py: xTB screen, then DFT on forms within 40 kJ/mol. Results go to tautomers.json (_reaction_shifts = change to each link dG).
- 05:30Z: C4 and Container 6 agree: ts_opt.py on this branch is the shared version, owned by Container 6 (C4: 7/7 of its guesses clean, xTB only). Added: energies of the separated reactants are checked BEFORE the DFT; a downhill check (xTB, along the DFT mode) and a "valid" flag in the JSON (exactly 1 imaginary mode and one side gives the reactants). All queued jobs have their energies except NH3+cyanamide_amidine, which now fails at once.
  PA1_shuttle (200) and SA1_ownH (252): both connect reactants to products. PN1 jobs restarted to use the new checks (only minutes lost).
- 06:05Z: tautomer batch DONE (translation/tautomers.py, tautomers.json). 94 species, 41 with alternatives. In the NH3 link table only PN1 moves (-10.9, already known); BN0-2, PA1, PA2, SA1 do not. Other solvents: H2S phosphotriester 48.2 -> 36.5, phosphoramidate 33.0 -> 21.3, pyrophosphate 34.3 -> 22.6 (product is P=S/OH, not P=O/SH); N2H4 amidine -12.4 -> -25.2. HF, HCN, MeOH, H2O: no change.
  Limits: 1,3-H shifts only (repeated), one GFN2 conformer per form, DFT only for forms within 40 kJ/mol in xTB. solvolysis.json itself is NOT edited.
- BN2 side finding (translation/bn2_aminoborane.py): the BN2 product's proton-shifted form is not stable; it falls apart to MeNH=BH2 + NH3. Chain -> MeNH=BH2 + MeNH2-BH3 costs only +5.2 (1 M, 240 K) and uses no NH3, so it is about as easy at equilibrium as the ammonolysis (+8.1), and easier when dilute. 2-unit chain, one conformer, no barrier computed. BN2 may need a barrier for this route too.
- Reference mismatch: linkchem.py takes liquid NH3 as PCM + RT ln 35; solvolysis/analyze.py (and ts_opt.py) take it from the vapour pressure. The second makes every ammonolysis dG 4.3 kJ/mol lower: BN2 8.1 -> 3.8, PA1 5.0 -> 0.7, SA1 6.1 -> 1.8, PA2 31.0 -> 26.7, PN1 40.7/61.4 -> 36.4/57.1. Neither is clearly right (vapour pressure is measured; PCM on both sides may cancel errors), so BN2, PA1 and SA1 are close to zero within error.
- Faster final Hessian: displaced SCFs start from the density at x0 (112-156 s against 196 s per SCF on PA1; Hessian elements agree within 8e-5). In ts_opt.py; end-to-end toy test passes. The running PN1 jobs started before this and need a restart once ts_conv.xyz exists (convwatch.sh wakes the session).
- PA1_NH4 sat idle until 06:03Z because a waiting script of mine matched its own command line. Fixed; it is running.
- 06:08Z: NH3 convention: prefer the vapour-pressure one (lower set: BN2 3.8, PA1 0.7, SA1 1.8, PA2 26.7, PN1 36.4/57.1). Against measured vapour pressures at 240 K, PCM over-binds NH3 by 4.3 kJ/mol but gets MeNH2 to within 1.0 (the other way), so the errors do not cancel when NH3 replaces MeNH2. MeNH2's pressure (0.27 bar) is estimated from its boiling point and heat of vaporisation, and ideal mixing is assumed. DFT error is still larger than the margins.
- 06:08Z: running translation/solventfree.py: routes that break PA1, SA1, PN1 and BN2 without NH3 (loss of amine or alcohol, O-to-N methyl shift, ring closure). Thermodynamics only.
- 06:32Z: solvent-free routes (translation/solventfree.py; dG 240 K, 1 M, one conformer each, no barriers): SA1 loses MeNH2 +119; PA1 loses MeOH +193 or MeNH2 +227: closed. PA1 O-to-N methyl shift -17.6: open, cuts the P-O-C link. BN2 split +5.2.
  PN1 ring closure to the cyclic trimer, per P-N unit: -15.3 (2-P chain -> 1-P) and +2.6 (3-P -> 2-P). Not converged with chain length (18 apart, mostly dispersion). Per ring (x3): -46 and +8. Even +8 allows about 0.02 M of ring at equilibrium, far more than a dilute genome holds, so both models say linear PN1 is only metastable in dilute solution. The same dilution argument applies to BN2 (0.07 M). It says nothing about speed. The larger ring (tetramer) was not tested; the "Me2PN monomer" route failed at the conformer step and has no number.
  From memory, unchecked: real poly(dimethylphosphazene) is made by condensation, not ring opening, and is stable at room temperature, which would fit "ring preferred, but slow".
- 06:33Z: untested NH3 route for the PA links: NH3 attacks the O-CH2 carbon (SN2), not P. dG -14.9 to the neutral acid MeP(O)(OH)NHMe + MeNH2, and more downhill once the acid gives its proton to NH3 (not computed). It cuts the same P-O-C link that PA2 rates as safe (+26.7 for attack at P), so PA2's margin does not protect that link. No barrier yet; the model uses O-CH3, and a real O-CH2-R chain should react more slowly. Proposed job: amm_PA_SN2 (small, no relay needed).
- 06:38Z: queue order now PN1_shuttle, PN1_NH4, PA1_NH4, amm_PA_SN2, amm_PAchain_SN2, split_BN2, BN2_shuttle, BN2_NH4, then the rest (agreed with the coordinator; PAchain added by me). At most 3 jobs: true memory peaks are 5.7 + 6.1 + 3.5 GB, more than the queue had sampled.
  New reaction types in barrier.py/ts_opt.py: "sn2:" (NH3 attacks carbon from behind, no proton moved, ion-pair product, xTB with ALPB acetonitrile for the guess; path_check rejects a Nu-C-O angle under 140) and "elim:" (one molecule splits). Unconstrained, xTB drifted to a FRONTSIDE path (74 deg, 57 kcal/mol against 34 from behind).
  Guess tests, xTB maximum: amm_PA_SN2 34 kcal/mol (O-CH3 model); amm_PAchain_SN2 28 (the real chain has O-CH2-N, which the O-CH3 model misses); split_BN2 58 but 4 imaginary modes, low confidence.
- translation/oalkyl.py running: dG of NH3 attack at the O-alkyl carbon over the registry backbones (carboxylic ester -11.4 so far).
- 07:20Z: O-alkyl sweep done (translation/oalkyl.py, oalkyl.json). NH3 attack at the O-alkyl carbon, dG 240 K: carboxylic ester -11.4, boronate -20.9, phosphonate -19.6 (O-CH3) / -16.7 (O-CH2CH3), phosphotriester -15.4, phosphoramidate diester -19.4, real phosphoramidate chain (P-O-CH2-NH-P) -10.7. All 7 are downhill, before counting the acid product losing its proton. So this is a general, open route: only the barrier can protect these links.
  The real phosphoramidate chain can also split with no NH3 (to P-OH + CH2=N-P): +16.6 at 1 M, about 2e-4 M of product at equilibrium, so it is open when dilute. No barrier computed.
  Limits: small neutral models, one conformer each. Charged backbones (phosphodiester anions, as in DNA) were not tested and usually resist this attack.
- 07:35Z: the coordinator runs three charged-backbone barriers on ws0-anion (dropped from this queue). That branch had the old ts_opt.py and "subst:" with an NH3 relay, which moves the proton in the same step and keeps NH3 off the back of the carbon. xTB scan maxima (kcal/mol), its setup against "sn2:": neutral triester 129 (angle 147) vs 31 (178); diester anion 151 (88) vs 45 (179). With NH4+ beside the anion: 41 (178). Scan maxima only, NOT barriers. They hint that charge slows the attack and pairing gives back a little of that.
  Working versions of all three are in barrier.py here. The charge is now summed over nucleophile + electrophile + relay (coordinator's fix); only sn2C_diester_* change.
- 07:39Z: reference energy for (MeO)2PO2- added (ts/cat_COP__O___O___OC.json); separated_G now uses cat_G for charged links, and cat_G takes the lowest of 8 GFN2 conformers (it used one). The better conformer is 6.2 lower in xTB but only 1.2 kJ/mol lower in the DFT composite. cat_G matches the solvolysis table to 0.01 kJ/mol for MeNH2 and MeOH. The TS guesses still use one conformer each, so expect a few kJ/mol of scatter between the three charged-backbone barriers. The NH4 pair barrier is counted from the separated ions, not from the ion pair.
- 07:44Z: running acn/ionpair.py: free energy of the NH4+ ... (MeO)2PO2- pair, the proper starting point for sn2C_diester_NH4pair (the coordinator agrees). In GFN2 + ALPB the pair is 57 kJ/mol below the proton-shifted form (acid + NH3). Barrier from the pair = reported dG_act minus dG_pair, if dG_pair is negative.
  Units: the charged-backbone scan maxima above are kcal/mol (129 / 190 / 172 kJ/mol).
- 07:46Z: acn/refconf.py queued after ionpair.py: DFT on the best 3 conformers of the neutral reference (MeO)3PO, asked for by the coordinator. The anion needs none: only 2 distinct conformers, both done.
- 08:00Z: ion pair NH4+ ... (MeO)2PO2- (acn/ionpair.py, ts/ionpair.json), dG from separated ions: -48.4 and -54.4 for the first two placements; the proton stays on N (acid + NH3 is about 56 higher). DFT reverses the GFN2 order, so ionpair2.py is running every distinct minimum within 4 kJ/mol. PROVISIONAL until that ends.
  The -54 is too strong as an absolute pairing energy: a Fuoss estimate at dielectric 22.4 gives about -12 kJ/mol (half paired near 2 mM). PCM leaves out the NH3 molecules that hold on to free NH4+. So do not use it to say how much is paired. The barrier FROM the pair (dG_act minus dG_pair) does not suffer from this, since free ions cancel out.
- 08:04Z: refconf.py done: (MeO)3PO has only 2 distinct conformers, 0.4 kJ/mol apart in DFT, so its reference stands. ionpair2.py is running 7 more pair placements.
- 08:38Z: amm_PN1_NH4 STOPPED at step 16; no result. From its first step the search followed the proton hopping between NH4+ and the bridging N (xTB mode: H only, no P-N motion), then slid into a minimum with NH3 leaving (2.42 -> 2.70 A) and P-N re-forming (2.04 -> 1.83). Files: work_tsopt_bad/amm_PN1_NH4_protonshift. LESSON: check at the start that the imaginary mode moves the attacking atom, not only a proton.
  Likely chemistry: the chain takes the proton first. NH4+ + chain -> NH3 + chain-H+: about -76 kJ/mol at the end N, -6 at the bridging N (GFN2/ALPB energies, rough; the end N is a model end effect, since a real chain has mostly bridging N). NH3 then attacks P. Without a base the xTB scan climbs to about 17 kcal/mol with no maximum; with a second NH3 as base there is a maximum (guess test running, scratchpad only, not in the repo yet).
  amm_PA_SN2 took the free slot at 08:34Z.
- Ion pair FINAL unless the last placement beats it: -58.8 kJ/mol from separated ions (10 of 11 distinct minima; three lie within 1.2). Barrier from the pair = dG_act + 58.8.
- 08:48Z: ion pair final: -58.8 (11 of 11 placements).
- New guess check in soft_scan: follow the guess's lowest xTB mode downhill both ways; reject unless one side is the reactants. It accepts 6 good guesses (PA1, SA1, PN1_shuttle, PA_SN2, split_BN2, PN1Hplus) and rejects PN1_NH4. A two-step reaction whose first step is found still passes.
- amm_PA1_NH4 FAILS that check, at its guess and at its current geometry: both sides give the 5-coordinate P with NH3 attached, so it is a proton shift INSIDE an intermediate. When it converges, treat its energy as one point on the acid route, not as the barrier. convwatch.sh now wakes the session at every newly converged search, before the long final Hessian.
- PN1 acid route rebuilt as amm_PN1Hplus_shuttle: the chain carries the proton on the N across from the leaving N (where GFN2 puts it, about 70 kJ/mol better than the bridging N), NH3 attacks P, a second NH3 relays. Passes the check; xTB scan maximum 98 kcal/mol (neutral PN1_shuttle 88; not barriers). Queued after amm_PA_SN2. Dropped: amm_PN1H_SN2 (no maximum) and amm_PN1H_base (the model's end N bonds to the second P).
- 08:47Z: two more guards in ts_opt.py. (1) "subst:" at a saturated carbon is refused, and every "sn2:" guess must have an attack angle of at least 155 deg: the reactant/product check alone does NOT catch a frontside path, because that path joins the same two ends. (2) A result that is not a valid barrier is saved with NOT_A_BARRIER and dG_of_this_point_kJ, with no dG_act and no rate. The running PA1_NH4 process predates this: restart it when it converges, so its output gets that label. A partway point is not a bound on the barrier for the link.
