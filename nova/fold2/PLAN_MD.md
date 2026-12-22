# Plan: replace built-fold scoring with populations from explicit-solvent MD (container 8, 22 Dec)
Status: PLAN ONLY. Nothing here has been run except the timings and parameter checks marked "measured".
**Superseded the same day by PLAN_METHOD.md (cheaper, GFN-FF, coordinator's design). Kept as the fallback.**

## Question
Do the letters determine the fold of a nova 12-mer? Answer it from how often each contact is formed at 300 K, not from
minima + RRHO (gdiag8: ~50 kJ/mol scatter). Explicit acetonitrile is still a stand-in for the nova solvents, so a
positive result still only means "possible in principle".

## Measured here (4 CPU cores, no GPU; short 30-s timings, provisional Gasteiger charges)
| What | Speed |
|---|---|
| mPE 12-mer + 2,200 acetonitriles (13,502 atoms, 0.69 g/cc), GROMACS, 2 fs / 3 fs | 71 / 119 ns/day |
| same box, OpenMM CPU, 4 fs | 25 ns/day |
| mPE in implicit solvent (GBn2), OpenMM, 4 fs, 1 core | 26 ns/day |
| AIMNet2 (machine-learned potential), aminoborane / thiazyl_phos 12-mer, gas phase, 2 threads, 1 fs | 1.0 / 0.8 ns/day |
- 4 fs crashed in GROMACS (LINCS), so use 2-3 fs. Budgets below assume 100 ns/day.
- AIMNet2 is far too slow to sample folding. It is only useful for cheap reference energies.
- Parameters (GAFF2): mPE is covered. thiazyl_phos gets types, but the backbone torsion S-N=P-N (sy-ne-py-ne) is a guess
  with penalty 194, so it must be refitted. aminoborane fails: GAFF2 has no boron, so every B term must be derived.

## Gates (criteria fixed now; stop at the first failure after one repair attempt)
0. Force field for mPE. RESP charges, and aryl-alkyne torsion and stacked-dimer curves against DFT (pyscf is installed).
   Pass: torsion RMSE <= 2 kJ/mol; stacking well depth within 20%. Also acetonitrile density within 3% of 0.78 g/cc
   (a 4-ps constant-pressure test expanded the box to about half that density; cause not established, so check this first).
1. Does a helix hold where it should and melt where it should? Start from helix8_s5, 2 runs x 50 ns in acetonitrile
   and in chloroform (200 ns, ~2 days). Pass: mean i/i+6 contacts >= 4 of 6 in acetonitrile and clearly fewer in
   chloroform. Failing to melt in 50 ns is inconclusive, not a failure.
2. Does it fold from scratch? REST2 (only the solute is heated), ~8 replicas x 100 ns, once from the helix and once from an
   extended chain (1.6 us, ~16 days on one container). Pass: both starts give the same helix population within 10
   percentage points, and it is the majority state in acetonitrile.
3. One nova family: thiazyl_phos first (only torsions to refit), aminoborane later. Fit to DFT, test on held-out conformers.
   Pass: held-out relative energies RMSE <= 4 kJ/mol. Then 2 sequences as a pilot, 2 starts each.
4. The screen: 8 sequences x 2 starts x 800 ns = 12.8 us per family and solvent, ~128 days on one container.
   Same signal as before (same-sequence minus different-sequence contact similarity; CLEAR+ > 0.15, CLEAR- < 0.05), but
   only if same-sequence similarity is >= 0.8. Otherwise the verdict is "not converged".

## Consequences
- Gates 0-1 fit on this CPU (about 3 days; the DFT part of that is a guess). Gate 2 is slow but possible.
- Gate 4 does not fit on CPU. Finishing one family in 2 weeks needs ~900 ns/day, so a GPU (speed not tested here).
- mPE tests folding, not sequence control. A pass there does not show the method can detect a sequence effect;
  the gate-3 pilot is the first look at that.

## What experiment gives us
- Tethered bis-hexamer mPE with triethylene glycol side chains: helical in acetonitrile, fully denatured only in
  CHCl3, CH2Cl2 and 1,2-dichloroethane (Hill & Moore, PNAS 2002, PMC122720). No delta-G values are reported there.
- Prince et al., JACS 1999, 121, 3114 (abstract only): chains of more than 8 units fold in acetonitrile; stability grows
  linearly with length. The full text may hold a delta-G for the 12-mer; not read, so gates 1-2 are qualitative.
- Our mPE has shorter side chains (2-methoxyethyl esters), so the match to experiment is approximate.
- Precedent: a Clemson thesis (Ha Nguyen, 2011) reports replica-exchange MD matching experiment for 8 known mPE systems.
  Only its abstract was readable.

## Setup
micromamba, conda-forge: env 1 = openmm ambertools openmmforcefields openff-toolkit openmmtools pymbar rdkit packmol; env 2 =
'gromacs=*=nompi*'. The conda GROMACS build has no PLUMED/REST2 tested yet: check that before gate 2.
Settings timed: GAFF2, PME, 0.9 nm cutoffs, H-bond constraints, hydrogen mass 3.024, v-rescale 300 K.
Container 1 has restarted the GFN-FF control on ws1-fold with a capped bias; that is separate from this plan.

## ACTIVE AGAIN: the user said "Start explicit solvent" (22 Dec, ~08:00)
### Gate 0 pass criteria, fixed before any gate-0 data
References: experiment for densities; B3LYP-D3(BJ)/def2-TZVP (counterpoise-corrected
for dimers) for energies, on B3LYP-D3(BJ)/def2-SVP geometries. SAPT0/jun-cc-pVDZ at each well bottom as an independent check.
(Changed from wB97M-V before any gate-0 data: that did not finish one monomer in 100 s here.) Force field: GAFF2 with RESP
charges (HF/6-31G*) fitted on a capped repeat unit.
- (a) Density at 298 K, 1 bar: acetonitrile within 3% of 0.776 g/cc; chloroform within 3% of 1.479 g/cc (needed in gate 1).
- (b) Torsions: relaxed-geometry profiles, RMSE <= 2 kJ/mol each, for aryl-C#C-aryl twist (diphenylacetylene) and aryl-ester
  twist (methyl benzoate).
- (c) Stacking: methyl benzoate dimer, parallel-displaced and antiparallel. Rigid distance scans: well depth within 20% and best
  distance within 0.2 A, for both.
- One repair attempt per item. The final set must pass (a), (b) and (c) together. If an item still fails: stop, report, no gate 1.
- Not covered by gate 0: whether the balance of solvent and stacking is right. That is what gate 1 tests.
- Added 22 Dec 15:02, before any dimer data (coordinator's question): what if the stacking references disagree, or agree and are both off?
  wB97M-V/def2-TZVP (counterpoise-corrected) is run at the best distance of BOTH orientations regardless: 2 points, slow but possible.
  If its well depth differs from B3LYP-D3(BJ) by more than 20%, wB97M-V is the depth reference; otherwise B3LYP-D3(BJ) stays.
  SAPT0 is reported but never decides. Distances always come from the B3LYP-D3(BJ) scan. If the wB97M-V points can't be
  finished and SAPT0 and B3LYP-D3(BJ) differ by more than 20%, item (c) is unresolved, which counts as not passed. wB97M-V is still an
  approximation, not a coupled-cluster benchmark.

### Gate 0 results log
- (a) 15:15. Acetonitrile (GAFF2 + RESP): 0.7546 +- 0.0005 g/cc = -2.8%: PASS, close to the limit.
- (a) 15:15. Chloroform (GAFF2 + RESP): 1.422 +- 0.002 g/cc in the last 0.6 ns = -3.9%: FAIL. Its one repair: the published
  chloroform model shipped with AmberTools (frcmod.chcl3), unmodified, 2.5 ns.
- (b) 16:20. Aryl-ester twist: RMSE 0.99 kJ/mol: PASS. Aryl-alkyne-aryl twist: RMSE 1.70: PASS, but with the wrong shape: GAFF2 prefers
  crossed rings by 0.6 kJ/mol, the reference prefers flat rings by 3.9. It passes only because the effect is small. mPE has 11 such links,
  so it is corrected anyway, before any gate-1 run: + A*sin^2(twist), A fitted to the diphenylacetylene reference only (twist_fix.json; RMSE falls
  to about 0.03). This uses item (b)'s one repair. Direction to keep in mind: flat links are closer to the helix, so the fix may help it a
  little, and B3LYP may overstate the preference for flat rings. Gate 1 therefore reports results with this term stated.
- (c) partial, 2 of 7 distances per orientation: no verdict yet.
- (a) 17:12. Chloroform repair (published AmberTools model, unmodified): 1.4675 +- 0.0006 g/cc over 2 ns = -0.8%: PASS. Item (a) passes. Gate 1 must use
  this model for chloroform.
- (c) 17:12, 6 of 7 distances: force field 7.7% (parallel-displaced) and 5.4% (antiparallel) too shallow, best distance 3.4 A in both methods.
  Not final: the 3.2 A points and the wB97M-V depth check are still to come.
- (c) 17:48. SAPT0 agrees with B3LYP-D3(BJ) at the well bottoms: parallel-displaced -21.3 (3.45 A), antiparallel -23.1 (3.40 A) kJ/mol. wB97M-V running.
- (c) 19:11, FINAL. Well depth, kJ/mol (parallel-displaced / antiparallel): B3LYP-D3(BJ) -23.6 / -22.4; wB97M-V -22.9 / -21.5; SAPT0 -21.3 / -23.1;
  force field -21.7 / -21.4. wB97M-V is within 5% of B3LYP-D3(BJ), so B3LYP-D3(BJ) stays the reference. Force field 8.1% / 4.4% too shallow, best distance
  0.02 / 0.08 A too short: PASS.
- **GATE 0 PASSES (19:11).** (a) densities -2.8% / -0.8% (chloroform by its repair); (b) torsions 0.99 and 0.02 kJ/mol (alkyne by its repair; 1.70 before);
  (c) as above. None of the repairs touches another item. Weak spots: acetonitrile is close to its limit; the solvent-stacking balance is untested.
### Gate 1 (started 22 Dec 19:13; rules in SCREEN_AND_GATE1.md section 4)
- gate1/run1.sh SCRATCH: 2 x 50 ns acetonitrile (~28 h), then 2 x 50 ns chloroform (~14 h). Rerun the same command to resume.
  Checkpoints: branch ws8-ckpt (md.cpt, md.tpr, trajectory; put back under SCRATCH/g1/<run>/). Results: gate1/gate1.json, gate1/run1.log.
  Solute restrained only while the solvent settles (50 ps + 200 ps), then free.
