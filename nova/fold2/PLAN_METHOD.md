# Plan: folding free energy from populations, GFN-FF kept (container 8, 22 Dec; design set by the coordinator)
Replaces PLAN_MD.md as the active plan. PLAN_MD.md (explicit solvent, needs a GPU) stays as the fallback if this fails.
Everything is GFN-FF + ALPB acetonitrile at 298 K: a stand-in for the nova solvents, so "possible in principle" at best.

## Two cautions about the reasoning
- The ~50 kJ/mol helix spread is not only a harmonic-entropy problem. The bare energies already spread 48 kJ/mol
  (GFN-FF) and 52 (GFN2) over 4 helices. Populations average over that spread, so the method change is still right.
- The potential is not cleared yet. GFN-FF and GFN2 agree that a helix is lowest, but not on which one (fold8b: 0 in GFN-FF, +48 in GFN2).
  A converged GFN-FF answer is a statement about GFN-FF.

## Measured inputs
- Plain GFN-FF/ALPB MD of the mPE 12-mer: ~9 min per 25 ps per core with 4 jobs running (diag8 D) = 6 core-h per ns.
- This xtb is a static binary with no PLUMED in it. So: umbrella sampling with xtb's harmonic distance restraints.
- The earlier 50-ps helix MD (helix8) did not fail: it was killed from outside at 3.5 ps, all 6 contacts intact.
- Step 2 is already done from saved structures (cv8.py, cv8.json; 35 helices, 208 MTD minima):
  | CV | helices min / median / max | MTD minima min / median / max | separates? |
  |---|---|---|---|
  | d6: mean ring distance i/i+6 (A) | 4.5 / 5.3 / 6.8 | 8.1 / 19.2 / 31.5 | yes, no overlap |
  | helix contacts (of 6) | 5 / 6 / 6 | 0 / 0 / 4 | yes, but a step function: cannot be biased |
  | backbone RMSD to helix8_s5 (A) | 0 / 3.2 / 4.6 | 4.3 / 9.5 / 15.9 | slight overlap |
  | radius of gyration (A) | 8.4 / 9.0 / 10.1 | 8.4 / 12.5 / 19.0 | overlaps |
  Choice: **d6**. (Helices were selected as >= 5 contacts, so the contact row is partly true by construction.)

## Steps (1 container = 4 cores)
1. Stability (hold8.py). Unbiased MD, 298 K, from 4 different vtight helices x 500 ps = 2 ns. 12 core-h, ~3 h.
   Read the last 100 ps of each run. Melts: mean contacts < 3 in >= 3 of 4 runs -> report and stop. Holds: mean >= 4 in
   >= 3 of 4. Anything else is mixed: report and extend. Holding for 500 ps does not prove the helix is stable, only
   that it isn't instantly wrong. Any frame that fails the bond check ends that run.
2. CV: done, above.
3. Umbrella sampling on the six i/i+6 ring distances, all restrained to one target per window. ~12 windows, 5 to 24 A,
   500 ps each (first 100 ps dropped) = 6 ns = 36 core-h, ~9 h per start. MBAR (pymbar) removes the bias.
   Folded = d6 < 7.5 A (middle of the gap). dG = -RT ln(P_folded / P_unfolded).
   First: confirm xtb's restraint formula numerically, and that neighbouring windows overlap; add windows if not.
4. Error bar: block averaging, plus 3 independent sets (from helix, from extended, from an MTD minimum). ~108 core-h, ~27 h
   in all. Quote the larger of block error and spread between sets.
5. Gate: dG favours the helix, error <= 10 kJ/mol, and the helix-start and extended-start sets agree within error.
   If not: say so and stop. No nova sequence before this passes.
6. Nova sequences. At most mPE's cost: 8 sequences x 2 starts x 36 core-h = 576 core-h, ~6 days per family and solvent
   (aminoborane is smaller, so probably less; not measured). FLAG: d6 is mPE's own helix coordinate. The nova chains
   have no known fold, so "folded" must be defined first. Without that, only contact-map populations can be compared
   between sequences. Settle this at the gate.
All steps fit 4 cores; only step 6 is long.

## Revision 1 (22 Dec, 04:10; agreed with the coordinator except where marked "proposal")
- Coordinator's reading: because the ~50 kJ/mol spread is in the bare energies too, step 1 is a real test of the potential.
- Nova question changed. No reference fold is chosen. A sequence passes only if (a) it has a compact basin separated from
  the extended state (coordinate: Rg), (b) that basin is structurally narrow (pairwise RMSD spread, cluster count at a
  fixed cutoff), and (c) the narrowness depends on the sequence. Compact but broad = molten globule, a real negative.
- Rg is used for mPE as well, next to d6. Rg alone does not identify the helix: helices 8.4-10.1 A, unfolded minima 8.4-19.0 A.
- Rg can be biased exactly in this xtb (rgtest8.py): restraints with target 0 on all 66 ring pairs equal k*N^2*Rg^2
  of the 12 ring atoms, and xtb's restraint energy is k*(r-r0)^2 to all printed digits (2 structures, targets 0 and 10 A).
  This Rg is over ring atoms only, not the mass-weighted all-atom Rg in cv8.py.
- Negative control. Scrambled mPE does not exist: mPE is 12 identical units, and it is also an all-identical chain that does
  fold. So neither suggested control works for mPE. Proposal, both through the identical protocol:
  1. A mixed meta/para-linked isomer of the same chain (same formula, regular helix blocked). Sets the scale for
     "broad". No experimental data known to me for it.
  2. mPE in ALPB chloroform, where a closely related mPE is unfolded in experiment (PMC122720). Tests the potential.
  Scrambling still works for the nova sequences, which have mixed letters.
- WARNING on control 2: single points at the acetonitrile geometries (helix8_s5 vs MTD minimum mtd_0) put the helix 40.5 kJ/mol
  lower in acetonitrile but 102.5 lower in chloroform. Experiment goes the other way. One pair, no relaxation, no
  entropy, so not a verdict, but it suggests GFN-FF/ALPB may have the solvent trend backwards. If the sampled free energies
  confirm it, no solvent-dependent fold claim from this model can be trusted.
- mPE is achiral, so both helix hands count as the same fold when measuring narrowness.
- Step 6 is capped: after the mPE gate, propose one solvent and 2-3 sequences plus a scrambled control.

## Revision 2 (22 Dec, 04:10; coordinator's decision): two-solvent gate comes straight after step 1, before everything else
- Run the d6 umbrella set (step 3) for mPE in ALPB acetonitrile AND ALPB chloroform. Compare free energies, not single points.
  ddG = dG(acetonitrile) - dG(chloroform), where dG < 0 favours the helix. Experiment (closely related mPE) wants ddG < 0.
- Readings, fixed now. The error is that of ddG (block error or spread between starts, whichever is larger):
  - RIGHT: ddG < 0 by more than 2 errors -> the solvent model is usable; carry on.
  - BACKWARDS: ddG > 0 by more than 2 errors -> implicit solvent can't represent this folding. Stop.
  - FLAT: |ddG| within 2 errors, with an error <= 5 kJ/mol -> also a stop.
  - Within 2 errors but with a larger error -> not converged, no verdict; sample more.
- Cheap cross-check with less noise: re-evaluate the saved acetonitrile frames in chloroform and reweight. The same frames are
  used for both solvents, so the packing scatter mostly cancels. It must agree with the direct ddG.
- Why it may fail: ALPB describes the solvent as a continuum. It has no explicit solvent-solvent structure, which is
  thought to matter in solvophobic collapse.
- If it stops here: the question needs explicit solvent (PLAN_MD.md). On this machine the mPE part would be slow but
  possible (~16 days per solvent); the sequence screen would not fit.
- Scope: every nova fold result so far used ALPB stand-ins. If the trend is backwards, that caveat applies to ALL of
  them, not just mPE.
- Cost: 36 core-h per start and solvent; 2 starts x 2 solvents = 144 core-h, ~36 h on 4 cores.
- The meta/para isomer is accepted as the negative control for uniqueness (after this gate).

## Step 1 result (22 Dec, 07:53): MELTS -> stop, by the rule fixed above
| start helix | length | contacts, last 100 ps (of 6) | d6, last 100 ps (A) | folded (d6 < 7.5 A) in last 250 ps |
|---|---|---|---|---|
| fold8b | 500 ps | 0.01 | 23.3 | 0% |
| helix8_s11 | 500 ps | 0.74 | 14.1 | 0% |
| helix8_s5 | 500 ps | 1.41 | 16.2 | 0% |
| helix8_s8 | 43 ps, then a bond-check failure | 2.87 (over 43 ps) | 9.6 | - |
- Contacts and d6 agree, so the MIXED exception does not apply. Three independent runs, same outcome.
- helix8_s5 re-formed to 5 of 6 contacts at 75-100 ps before opening for good: the model can form the helix but does not hold it.
- Reading: GFN-FF + ALPB acetonitrile at 298 K does not keep mPE folded, although a closely related mPE folds in experiment.
  The -55 kJ/mol helix advantage was a statement about single minima; the freedom of the open chain outweighs it at 298 K.
  So energies of minima from this model can't be used to say what folds.
- Limits: 3 runs of 500 ps, no folding free energy measured, and our side chains are shorter than those in experiment. No return
  to the helix was seen in the last 250 ps, but slow refolding on a longer timescale is not excluded.
- Solvent cross-check (solv8.py, 1,234 frames re-evaluated in chloroform): NO VERDICT. ddG is +16.2 kJ/mol from averages and
  +1.7 from exponential averaging, where runs differ in sign (-4.4 to +20.9). Frame scatter (11-16 kJ/mol) is
  too large for reweighting. It does not confirm that the solvent trend is backwards, and does not clear it.
- Two-solvent gate (~36 h): NOT started. It asks if solvent changes the folding free energy correctly, but the model already fails
  the simpler test in acetonitrile. It would still tell us how far to trust ALPB elsewhere; the coordinator decides.
- Next option: explicit solvent (PLAN_MD.md). Its gates 0-1 are ~3 days here, gate 2 ~16 days, the screen needs a GPU.
