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
