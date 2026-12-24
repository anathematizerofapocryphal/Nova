# Container 8 handoff (branch ws8-fold-b)

What: Container 1's fold-control grid (nova/fold2), split off. Container 8 runs aminoborane and thiazyl_phos
(4 solvents x 4 sequences x 2 replicates, L=12 before L=20). Container 1 keeps mixPA_BN_one, phosphoramidate, peptide
and merges res2/*.json from this branch. pipe2.py is unchanged from ws1-fold (bbcd20f) so results stay comparable.

Resume in a fresh container:
1. Clone, `git checkout ws8-fold-b`, `bash setup.sh` (then `git status` shows setup.sh's symlinks; add them to .git/info/exclude).
2. CREST 3.0.2 (only CREGEN is used): unpack crest-gnu-12-ubuntu-latest.tar.xz into
   /tmp/claude-0/s/896897913777/scratchpad/crest/, then move crest/crest to crest/real/crest.
3. `cd nova/fold2; . /tmp/claude-0/s/494505667444/scratchpad/venv/bin/activate; export OMP_NUM_THREADS=1 OPENBLAS_CORETYPE=Haswell;
   ulimit -s unlimited; F2FAMS=aminoborane,thiazyl_phos nohup python run12_c8.py 4 >> pipe2_c8.log 2>&1 &` and `nohup ./pusher8.sh &`.
   It picks up from ck/<run>/state.json. A piece that was mid-MD when the container died is redone from its last checkpoint.
   run12_c8.py calls pipe2.run unchanged on the L=12 tasks only. L=20 is ON HOLD until Container 1 decides
   len_L20.txt across all five families and pushes it to ws1-fold; copy it here, then run `python pipe2.py 4`.
   Do not let gate2.py decide on this branch.
4. `python analyze.py 240 res2` gives the table (E, G, U weightings).

Caveats for any verdict: ALPB solvents are 298 K stand-ins, energies are GFN-FF, and a signal means "possible in
principle" for the backbone, not a prediction for a nova solvent.

## Status
- ~04:10 UTC 15 Dec: started, 64 L=12 runs queued, none finished.
- 04:12 UTC: switched to run12_c8.py (L=20 on hold). The 3 mixPA files in res2/ are Container 1's, not mine.
- 10:20 UTC: 7/64 finished, 4 failed (aminoborane CH2Cl2): apsbbbpbbspa r0 (md-fail 3) and r1 (md-fail 2),
  pbpsbpbbabaa r0 (md-fail 9), pbabapassppp r1 (opt-fail 13). md-fail = "MD is unstable, emergency exit" in under 6 ps on
  all 3 tries. opt-fail = every snapshot opt died with "ANC generation failed, not enough modes" (cause not checked; might
  mean a distorted or broken structure, unconfirmed). Checkpoints are kept, so a failed run resumes where it stopped.
  Decision: keep the queue going unchanged, and after the L=12 pass run the failed tasks once more through
  unchanged pipe2.run (a retry may fail the same way if xtb's MD is deterministic; not tested). Asked Container 1 how it
  handles these, so both branches treat failures the same way. Note: with both apsbbbpbbspa replicates failed,
  aminoborane/CH2Cl2 cannot get a verdict (analyze.py needs 2 replicates for all 4 sequences).
- 10:25 UTC, retry policy: follow Container 1 so both branches match. (a) Its pipe2 patch: an md-fail at k>1 with
  >= 60% of the sampling done finalises the run from the pieces it has (st["short"]). It isn't on ws1-fold yet; I'll
  cherry-pick it and restart run12_c8.py once it is. (b) One retry pass of pipe2 after L=12. (c) A run that fails twice
  is reported as missing in RESULTS.md, not replaced. I'm not following the coordinator's idea (0.5 fs / SHAKE,
  check for B-Cl or H-Cl): the solvent is implicit ALPB, so there are no Cl atoms; neither backbone contains Cl;
  GFN-FF can't form new bonds; and pipe2's notes say SHAKE finds no bonds under GFN-FF. A 0.5 fs rerun would also
  make these runs incomparable with Container 1's. If the retry fails, I could run 0.5 fs separately as a flagged
  diagnostic only.
- 10:30 UTC: applied the pipe2.py part of Container 1's ecf4497 (late-blow-up finalise); pipe2.py now matches
  ws1-fold. Restarted run12_c8.py, which also gives the 4 failed runs their one retry now, since the driver resumes any
  task that has no res2 file. Runs that fail from here on get their single retry after the L=12 pass.
- 12:25 UTC: 11/64 done. Retry results: apsbbbpbbspa_r1 now ok (finalised at 296 ps by the 60% rule; only 3 conformers
  in the final 10 kcal/mol window). Failed twice, so MISSING per policy (aminoborane/CH2Cl2): apsbbbpbbspa_r0 (md-fail 5),
  pbabapassppp_r1 (opt-fail 13, ~375 ps sampled), pbpsbpbbabaa_r0 (opt-fail 10, ~300+ ps sampled).
  Cause checked: in the failed pieces every MD frame fails fs.topo_ok, so the chain broke during MD, and the snapshot opts
  then die ("not enough modes"). Every conformer in all saved opt_k ensembles (all 18 aminoborane ck dirs) passes
  topo_ok, so finished results are not contaminated. => aminoborane/CH2Cl2 L=12 cannot get a verdict (5/8 runs, only
  one sequence with both replicates). Asked Container 1 whether the 60% rule should also cover opt-fail (it would save
  2 of the 3). Missing runs go in RESULTS.md via Container 1 (its file; I don't edit it here, to avoid merge conflicts).
- 12:30 UTC, coordinator's suggestion (restrain the B-N backbone during MTD for aminoborane): not adopted for now.
  So far the breakage shows up only in CH2Cl2. All 8 acetone runs and both acetonitrile runs started so far have intact
  topology in every saved ensemble, so "every solvent" isn't supported yet. Adopting it would mean rerunning all
  aminoborane runs (11 finished or in progress), and restrained sampling isn't the same method as the other four
  families. Revisit if acetonitrile or hexane runs also fail. Then: restrain in a separate, flagged aminoborane set,
  keep the unrestrained results, and report both.
- 12:35 UTC: applied the pipe2.py part of ws1-fold 61d37a2 (the 60% rule now also covers opt-fail); pipe2.py matches
  ws1-fold again. Reran pbabapassppp_r1 and pbpsbpbbabaa_r0 (CH2Cl2) in a separate 2-worker process. The main driver
  still has the old code in memory, but runs that fail from here on get their retry with the new code after L=12, which
  ends the same way.
- 14:20 UTC: 17/64 runs done. Both 61d37a2 reruns were finalised: pbpsbpbbabaa_r0 (n=2 conformers) and pbabapassppp_r1
  (n=46). CH2Cl2 is now 7/8; only apsbbbpbbspa_r0 is missing, so still no verdict.
  FIRST VERDICT, aminoborane L=12 acetone (8/8 runs, all at the full 450 ps): CLEAR- under all three weightings.
  Signal E -0.04, G -0.02, U +0.03 (CLEAR- means < 0.05; U is nearest the line). Same-sequence similarity was no
  higher than different-sequence similarity. Caveats: 298 K ALPB stand-in for the solvent, GFN-FF energies, short
  search (450 ps per run); the verdict is about "possible in principle" for this backbone, not a nova-solvent prediction.
- 18:20 UTC: 23/64 done. Aminoborane L=12 acetonitrile complete (8/8, all 450 ps, no failures): CLEAR- in all three
  weightings. Signal E -0.04, G +0.01, U +0.03. Same caveats as acetone. No chain breakage in acetonitrile, which backs
  the call not to restrain the backbone (it has only happened in CH2Cl2 so far).
- 22:15 UTC 15 Dec: STOPPED on the user's request (the account hit its cloud-container limit). 29/64 L=12 runs done:
  aminoborane acetone 8/8 (CLEAR-), acetonitrile 8/8 (CLEAR-), CH2Cl2 7/8 (apsbbbpbbspa_r0 missing, no verdict),
  hexane 6/8. thiazyl_phos not started. Everything in ck/ is pushed; the pieces that were mid-MD at the stop get redone.
  To resume: steps 1-3 above (run12_c8.py + pusher8.sh). pipe2.py already includes ws1-fold ecf4497 and 61d37a2.
  Then a retry pass, then L=20 once Container 1 pushes len_L20.txt.

## 15 Dec 23:05 UTC: long queue (coordinator's budget plan; the user confirmed it replaces "stay idle")
- RUNNING: `nova/fold2/q8.sh`, launched with setsid nohup. It runs the rest of L=12, then one retry pass, then L=20 (both
  families), then one retry pass, through `run_c8.py` (unchanged pipe2.run; skips tasks listed twice in c8_fails.json,
  which counts as missing; apsbbbpbbspa_r0 is seeded there). pusher8.sh pushes every 25 min. q8.sh writes ~/WAKE
  (one line) if the queue empties, more than 3 runs fail in a row, the disk passes 90%, or the driver crashes.
- Resume in a fresh container: setup steps 1-2 above, then `cd nova/fold2 && rm -f ~/WAKE && setsid nohup ./q8.sh &`.
- pipe2.py now equals ws1-fold 28787a9 (adds GAS_FALLBACK/NOPT for Container 1's control; screen defaults unchanged).
- mPE positive control: NOT run here. Container 1 resumed it at 22:30 UTC on 15 Dec (ws1-fold 28787a9), so running it
  here would only duplicate it.
- L=20 length x0.3 (len_L20.txt), set without waiting for Container 1 (paused until Sun). The gate rule gives x1 only if
  EVERY finished L=12 condition is ambiguous. Aminoborane acetone and acetonitrile are already CLEAR-, so the
  five-family decision can only be x0.3, whatever the remaining results.
- Rough load: ~34 L=12 runs (~20 h on 4 cores), then 64 L=20 runs (estimated ~100 h; not measured). That's more than
  the ~85 h until the reset, so no extra jobs were added.

## 15 Dec 23:20 UTC: positive control failed, so the old-sampler queue is STOPPED
- Container 1's mPE control (ws1-fold 75f07d0, RESULTS.md) found at most 2 of 6 helix contacts, the replicates disagree,
  and every replicate broke (detached atoms). So every L=12 CLEAR- so far, mine included, means "not detectable with this
  sampler", NOT "no sequence control". q8.sh is stopped; L=20 is not run. ~/WAKE was not written for this.
- Running now: diag8.py (4 cores, ~2-3.5 h). Four variants on the same intact mPE start: baseline, kpush capped at
  100 atoms, dt 0.5 fs, no bias. It writes diag8.json, then ~/WAKE.
  Why test first: the coordinator blames kpush scaling with atom count. But xtb's bias acts on an atom-averaged RMSD, so
  N-scaling should give about the same force per atom at any size. That's my reading, unverified, so I'm testing it
  rather than assuming.
- Next (after diag8): put the winning change plus a per-frame integrity check (cut the trajectory at the first frame
  failing topo_ok, continue from the last intact frame) into pipe2 behind flags that default to the old behaviour.
  Then rerun the mPE control, then re-screen L=12 with the fixed sampler into separate dirs (res3/, ck3/). L=20 only
  if the control folds.

## 16 Dec 01:55 UTC: diag8 result and the fixed sampler
- diag8 (mPE, acetonitrile, one trajectory per variant; run 1 = 75 ps, cut by a container restart; run 2 = 200 ps):
  topology breaks: A baseline 1 (run 2, piece 8); B kpush capped at 100 atoms 1 (run 1, piece 2); C dt 0.5 fs 2;
  D no bias 0 in 275 ps. So breaks are random, roughly 1 per 100-300 ps of biased MD. Capping kpush (3x weaker) did NOT
  stop them, and a smaller timestep made things no better. No bias gave none, but 275 ps is too short to rule out
  chance. => Kept pipe2's kpush (so the screen stays comparable) and added pipe2.FRAME_CHECK (default False = old
  behaviour): an MD piece is cut 1 ps before the first frame failing topo_ok and continues from there with fresh
  velocities (a partial piece), and optimised minima failing topo_ok are dropped. Caveat: this removes broken
  geometries; it doesn't stop the bias from breaking the chain, so some sampling time is lost to cut pieces.
- RUNNING: q8.sh (setsid). 1) ctrl8.py: Container 1's mPE control unchanged except FRAME_CHECK; writes res_ctrl8/, ck8/;
  4 replicates, run twice = one retry. Estimated ~6 h (not measured). It writes ~/WAKE when done so the control can be
  judged (ctrl_an.py). 2) C8_FIX=1 run_c8.py: L=12 re-screen of aminoborane + thiazyl_phos with FRAME_CHECK into
  res3/, ck3/ (work dir f2work8), plus a retry pass (~35 h estimated). 3) ~/WAKE "queue empty": L=20 only if the control folded.
- Resume after a restart: setup steps 1-2, then `cd nova/fold2 && rm -f ~/WAKE && setsid nohup ./q8.sh &`. Finished
  control replicates and screen runs are skipped; the rest resume from ck8/ and ck3/.

## 16 Dec 08:45 UTC: positive control, fixed sampler: STILL NOT FOLDED; the model favours the helix, so sampling is the problem
- ctrl8 (res_ctrl8/, ck8/): r1-r3 finished (450-470 ps). r0 failed twice (opt-fail 12), so it's missing. No broken
  conformers anywhere (FRAME_CHECK works). Lowest-E i/i+6 helix contacts (of 6): r0 0, r1 3, r2 0, r3 2. Replicate
  similarity 0.00-0.07, except r1-r3 0.36 (ctrl_an8.py = ctrl_an.py pointed at ck8/). => control FAILS again.
- helix8.py: 12 helices built (ring i / ring i+6 held at 3.4-4.6 A in the embedding), optimised gas then ALPB(acetonitrile).
  All 12 intact; 9 keep all 6 i/i+6 contacts. Best helix: 58.9 kJ/mol BELOW the lowest of 205 minima the sampler found
  across all 4 replicates (about 1.8 ns of MTD in total). Four helices are lower than anything the sampler found.
  => GFN-FF/ALPB favours the helix (electronic energy; no entropy term); the 450 ps MTD screen does not find it.
  So the L=12 CLEAR- verdicts (old or re-screen) only mean "not found by this sampler". A CLEAR+ would still count.
- helix8.py md: 50 ps unbiased MD from the best helix (stability check), result goes into helix8.json.
- L=20 NOT run (the control did not fold). The fixed-sampler L=12 re-screen keeps running in the meantime, as the coordinator
  asked, but its CLEAR- verdicts can't count as negatives. Asked the coordinator whether to switch the cores to a
  better sampler instead (longer MTD, or seeding each run with compact/folded starts, then testing it on the mPE control).

## 16 Dec 08:55 UTC: switched to built-fold scoring (coordinator's plan); every CLEAR- is VOID
- Every CLEAR- so far (aminoborane acetone and acetonitrile, and Container 1's) is VOID: the sampler can't find a fold the
  model favours (helix8). Also noted in RESULTS.md (appended, dated).
- The fixed-sampler L=12 re-screen is STOPPED (partial ck3/ kept; not used).
- helix8 MD check: the 50 ps unbiased MD from the best helix stopped after ~3.5 ps (7 frames, all with 6/6 helix
  contacts) -> inconclusive, not repeated.
- RUNNING: fold8.py (setsid; log fold8.log; results fold8.json, fold8_summary.txt; ~/WAKE at the end). (1) mPE control:
  8 built h6 helices vs the ck8/res_ctrl8 MTD minima; pass = dE < 0 and dG < 0 against every replicate. It stops and
  writes ~/WAKE if the control fails. (2) aminoborane: 4 sequences x {h3,h4,h5,h6 helix-like, hp hairpin, ext extended}
  x 6 embeddings x 4 solvents; best intact fold that keeps >= half its target contacts; RRHO 240 K; gaps dE, dG, dGe
  (ensemble over the MTD top-20) against each old-sampler MTD replicate (ck/, res2/; not rerun). U weighting has no
  meaning for a gap. Per-solvent verdict (ad hoc, mine): SEQ-DEP if the spread of per-sequence mean gaps is > 3x the
  mean replicate difference and > 5 kJ/mol; UNIFORM if the spread is below the noise; otherwise ambiguous.
- Caveats: compares minima plus harmonic RRHO only. The unfolded side's conformational entropy is only partly counted
  (top-20 minima), which favours the folds. Built folds are crude (anchor distance bounds), so a missed better fold
  makes the gap conservative. thiazyl_phos has NO MTD reference (never run), so it isn't scored yet.
- Resume after a restart: `cd nova/fold2 && rm -f ~/WAKE && setsid nohup python fold8.py 4 >> fold8.log &`. Finished
  optimisations are cached under the f2work8 scratch dir (lost with a new container; then it simply recomputes).
- 16 Dec 09:10 UTC: fold8 run 1 stopped with "control FAILED" (fold8_run1_summary.txt / fold8_run1.json), but that was the
  builder, not the method. Its best helix came from a direct ALPB opt and sat ~68 kJ/mol above helix8's gas-then-ALPB
  helix. With helix8's best helix plus RRHO (240 K), the control PASSES against every replicate: dE -59/-59/-87/-73,
  dG -/-11.2/-19.2/-11.8, dGe -/-10.5/-18.2/-11.1 kJ/mol (r0 has no res file, so no G). Note that RRHO shrinks the
  margin from ~60-90 to ~10-20 kJ/mol, so free-energy gaps here are small numbers on top of large energy terms.
  Fix (run 2, cache dir fold8b): every embedding is optimised both ways (direct ALPB, and gas then ALPB) and the lower one is
  kept; mPE uses helix8's stacking bounds (3.4-4.6 A) and 12 seeds; aminoborane uses 8 seeds. Relaunched ~09:05 UTC.
- 16 Dec 09:20 UTC: fold8 run 2 control also FAILED (fold8_run2_summary.txt): best of 12 built helices is 57 kJ/mol above
  helix8's best in E. dE was -2 to -31, but dG +21 to +30 kJ/mol vs MTD. Diagnosis: building is very random (helix8's 12
  helices span ~166 kJ/mol in E, probably mostly side-chain packing), and RRHO differs by ~16 kJ/mol between two good
  helices. "G(best of a few built folds)" may be too noisy to score anything. RUNNING rrho8.py (~1 h, ~/WAKE at the end):
  G for all 24 built mPE helices -> seed-to-seed spread of G. If that spread is larger than the gaps we need (~10-20
  kJ/mol), each built fold needs a local search (side-chain/conformer search kept inside the fold) before scoring.
  Aminoborane fold scoring is NOT started until then.
- 16 Dec ~09:10 UTC: rrho8 (rrho8.json): 19 of 24 built mPE helices are intact with 6/6 contacts. Spread among them:
  E 165 kJ/mol, G 153 kJ/mol, SD(G) 36 kJ/mol, corr(E,G) 0.94, so the scatter is packing (side-chain conformations), not
  RRHO. "G(best of N built folds)" is far too noisy for gaps of 10-20 kJ/mol. RUNNING local8.py (~1.5 h, ~/WAKE at the
  end): 4 helices (G_rel 0/26/64/153) each get a fold-restrained local search (4 x 25 ps pipe2-style MTD with the 6 ring
  i/i+6 distances held by $constrain k=0.5, then unrestrained opts of 25 snapshots per piece, best intact 6/6 + RRHO).
  Test: do the 4 starts converge (spread of a few kJ/mol)? If yes, built-fold scoring = embed several folds -> restrained
  local search each -> score. If no, the approach needs more than this.
- 16 Dec 09:05 UTC, coordinator: (1) the converged local8 spread becomes an explicit error bar on every dG; (2) report the
  absolute dG and the sequence-to-sequence differences; (3) if the 4 helices don't converge, say so and stop, don't pick a
  build. Note on (2): only the SYSTEMATIC part of the packing error cancels between sequences. The random build-to-build
  part (what rrho8 measured) doesn't, so sequence differences carry roughly sqrt(2) x the converged spread as their own error bar.

## 16 Dec 10:50 UTC: local8 did NOT converge -> STOPPED (coordinator's rule: say so, don't pick a build)
- local8.json, 4 built mPE helices after a fold-restrained local search (E / G relative to the lowest, kJ/mol):
  helix8_s5 11.5 / 0; fold8b h6_4 2.9 / 75.9; helix8_s8 46.2 / 36.2; helix8_s11 41.8 / 34.0 (they started 0 / 69 / 94 / 165 in E).
  The E spread fell from 165 to 43, but the G spread is 76.
- The fold8b "minimum" has 3 imaginary frequencies (-1440, -707, -59 cm-1), so it is NOT a minimum and its G is invalid.
  Without it, the 3 remaining starts still span ~35 kJ/mol in E and ~36 in G. => no convergence. Error bar >= ~35 kJ/mol,
  larger than the 10-20 kJ/mol gaps in question.
- New method flag: none of fold8 / rrho8 / local8 checked for imaginary frequencies before using G(RRHO). Some G values
  above (rrho8 spread, fold8 control gaps) may include non-minima. rrho8's "nimag" count was wrong (it counted any line
  containing "imag"). Any reuse needs a per-structure check of "# imaginary freq." in hess.log.
- State: nothing is running; cores idle; aminoborane fold scoring NOT started; thiazyl_phos never run. Ideas, NOT done
  (need a decision): longer or repeated restrained local searches until the minima stop improving (a convergence
  curve per start); re-optimise tighter (--opt vtight) and drop structures with imaginary modes; or score on E only with
  a separate entropy estimate. Each would first need to pass the mPE control.

## 16 Dec 11:00 UTC: METHOD VERDICT (coordinator) + last diagnostic gdiag8
- Verdict: GFN-FF/ALPB + RRHO can't resolve folding free energies here (error bar ~35 kJ/mol > 10-20 kJ/mol signal).
  Recorded in RESULTS.md. Every fold8 / rrho8 G is SUSPECT (no imaginary-mode check).
- RUNNING gdiag8.py (~1 h?, ~/WAKE at the end): 4 local8 helices + 4 lowest distinct ck8 MTD minima, each re-optimised
  --opt vtight, checked for imaginary modes (excluded if any) and for topology and helix contacts; E_FF, GFN2/ALPB single
  point, and mRRHO G at 240 K with sthr 50 (xtb default; xtb already uses Grimme's damped rotor treatment) and 100 cm-1.
  Gap = lowest helix - lowest MTD minimum per measure; error bar = spread within the helix set. DFT
  (B3LYP-D3BJ/def2-SVP) NOT run: 302 atoms is hours per structure on 4 cores.
- Afterwards: if the helix spread drops to a few kJ/mol, write the recipe here for a post-reset restart. If not, say
  the folding question needs a different method. Either way: don't score aminoborane and don't restart the screen.

## gdiag8 result (finished 16 Dec 10:52 UTC; written up 22 Dec after the weekly reset): built-fold scoring is NOT fixable this way
- All 8 structures (4 local8 helices, 4 lowest ck8 MTD minima) passed --opt vtight with 0 imaginary modes (the fold8b helix
  lost its 3 imaginary modes after the tight re-opt). gdiag8.json.
- Gap = lowest helix - lowest MTD minimum (kJ/mol), with the spread within the 4 helices as the error bar:
  E_FF -54.6 (47.7) | E_GFN2 -41.9 (51.8) | E_FF+G50 -31.0 (50.7) | E_FF+G100 -28.9 (50.5) | E_GFN2+G50 -21.4 (50.5) | E_GFN2+G100 -18.1 (48.2)
- Reading: a helix beats every MTD minimum in all six measures, so "the model favours the mPE helix" is robust. But the
  spread within the helix set stays ~50 kJ/mol with every energy and every mRRHO cutoff, larger than the gaps.
  The 100 cm-1 cutoff shifts all 8 structures by ~23-27 kJ/mol (nearly uniform) and fixes nothing. GFN-FF and GFN2
  disagree on which helix is best (fold8b: lowest in GFN-FF, +48 in GFN2), and one GFN-FF MTD minimum is +184 kJ/mol in
  GFN2. So the scatter is method error as well as sampling error.
- Verdict: G(built fold) - G(MTD minima) with GFN-FF geometries, GFN-FF or GFN2 energies and (m)RRHO can't resolve
  sequence-level folding free energies here. The folding question needs a different method.
- What I'd use (suggestion, not tested): estimate folding free energy from state populations in enhanced-sampling MD,
  not from minima plus RRHO. Replica-exchange (or REST2) MD in explicit solvent at the temperature of interest, with a
  force field validated first on the mPE control (helix population in acetonitrile vs experiment). The nova backbones
  (B-N, S=N-P) have no standard classical parameters, so they'd need fitted parameters or a validated
  machine-learned potential, plus DFT single points on sampled clusters to check the energies. That's a new project, not
  a patch, and needs a decision before any compute.
- As instructed: aminoborane NOT scored, screen NOT restarted. Nothing is running.

## 22 Dec: user asked for a plan for the replacement method -> nova/fold2/PLAN_MD.md
- Explicit-solvent MD with REST2, gated: mPE force field, helix hold/melt, fold from scratch, one nova family, screen.
- Measured: 71-119 ns/day on 4 cores. Gates 0-1 are ~3 days; the full screen (~128 container-days) needs a GPU.
- Awaiting the user's go for gates 0-1. Nothing is running. Tools are in scratch only (reinstall from the plan's Setup).
- 22 Dec 04:05: ACTIVE PLAN is now nova/fold2/PLAN_METHOD.md (coordinator's design: GFN-FF, umbrella sampling on d6,
  MBAR). PLAN_MD.md is the fallback. Next: step 1, hold8.py (4 helices x 500 ps unbiased; results in hold8.json).
- Step 1 launched 22 Dec ~04:06: `cd nova/fold2 && python hold8.py > hold8.log` (rerun the same command to resume; checkpoints in
  hold8_ck/, needs f2work8/gdiag8 only for the start structures). Rule added before any result: the contact count flickers
  near its cutoff, so if it says "melts" while d6 stays < 7.5 A, call it MIXED, not melted.
- 22 Dec 04:10: after step 1, go straight to the acetonitrile-vs-chloroform gate (PLAN_METHOD.md revision 2, rules fixed there).
  Then send the coordinator step 1 + gate result in 5 lines or fewer. No nova sequences before the gate passes.
- 22 Dec 06:05, INTERIM (step 1 about half done): the helices are melting. d6 per 25 ps rises from ~7-9 A to 9-17 A by 225-250 ps in all 3
  surviving runs, contacts mostly down to 0-3 of 6. helix8_s5 re-formed to 5 of 6 at 75-100 ps, then opened again. helix8_s8 ended at 43 ps (bond check).
  solv8.py (same frames in ALPB chloroform; resumable): first pass, 161 frames, ddG between -0.6 and +7.8 kJ/mol depending on
  the estimator, runs disagree in sign -> no verdict. To rerun denser when step 1 ends: `python solv8.py SCRATCH 4`.
- 22 Dec 07:55: STEP 1 VERDICT = MELTS (details in PLAN_METHOD.md). Stopped by the pre-set rule. Two-solvent gate and nova sequences not
  started. Nothing is running. Waiting for the coordinator/user: explicit solvent (PLAN_MD.md gates 0-1, ~3 days), or stop here.
- 22 Dec 07:58: coordinator decided: two-solvent gate will NOT be run; container stays idle. The explicit-solvent question is with the user.
  If yes: first send the coordinator the gate-0 pass criteria (already fixed in PLAN_MD.md), then start gate 0.
- 22 Dec 14:55: USER SAID GO for explicit solvent. Gate 0 running (nova/fold2/gate0): qm.py (references; resumable: rerun with the same
  item list), dens.sh (solvent densities), mm.py (force field vs reference). Criteria in PLAN_MD.md. Tools live in scratch 238311045798/scratchpad/mm.
- 22 Dec 15:00: coordinator asked for a paper screen first. Done: nova/fold2/SCREEN_AND_GATE1.md (budget table + pre-set gate-1 rules).
  thiazyl_phos moved to last (not ruled out); aminoborane in explicit NH3 is the first nova candidate. Gate 0 (mPE force field) keeps running: it is needed either way.
- 22 Dec 15:02: HOLD on gate 3: wait for C6's RING-CLOSURE barrier (chain to cyclic trimer; split_BN2 passed at 183 but tests something else) before any aminoborane work (SCREEN_AND_GATE1.md section 6).
- 22 Dec 17:15: gate 0 nearly done: (a) passes (MeCN -2.8%, CHCl3 repaired to -0.8%), (b) passes (twist term added), (c) on track (5-8% shallow of 20% allowed);
  waiting for the 3.2 A points, SAPT0 and wB97M-V (gate0/tail8.sh; results in qm.log/qm.jsonl). Gate-1 systems are BUILT, not run:
  gate1/build.py (output in SCRATCH/g1), gate1/{em,nvt,md}.mdp. Do not start gate 1 before (c) is final.
- 22 Dec 19:13: GATE 0 PASSED (PLAN_MD.md results log). GATE 1 RUNNING: `bash gate1/run1.sh SCRATCH >> gate1/run1.log` from nova/fold2. After a container
  reset: rebuild tools (PLAN_MD.md Setup), run gate1/restore.sh SCRATCH (pulls branch ws8-ckpt), rerun run1.sh. No rebuild of the systems needed.
- 22 Dec 19:55: off-machine restore TESTED: restore.sh pulled ws8-ckpt into an empty folder and acn_1 resumed from its checkpoint (0.74 -> 0.77 ns). A reset costs at most ~25 min of MD plus tool reinstall.
- 23 Dec 01:40: container restarted (disk intact, both runs checkpointed at 11.2 ns on shutdown); resumed with the same command, nothing lost.
- 23 Dec 23:50: acetonitrile SPLIT (0% / 62%) -> third run acn_3 (SCREEN_AND_GATE1.md section 9). Same resume command.
- 24 Dec 15:45: **GATE 1 ACETONITRILE RUNS VOID**: solvent H not made heavy, 3 fs steps, ~500 K instead of 298 K (SCREEN_AND_GATE1.md section 10). Do not quote 0/62/37%. Do not restart from ws8-ckpt acn_*.
- 24 Dec 17:00: GATE 1 RESTARTED from scratch with fixed settings (2 fs, pressure/temperature coupling every 4 steps) and a temperature/density guard (SCREEN_AND_GATE1.md sections 10-11).
