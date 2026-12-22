# WS1 fold control (nova/fold2): do the letters determine the fold?

Status 15 Dec 01:10 UTC: sampler replaced by the checkpointed pipe2.py (see below); CREST results (res/, 3 runs) kept
only as a reference. New results go to res2/.

## 15 Dec: why CREST was replaced, and what pipe2 does
- Container resets (15:31, ~18:00, 23:56 on 14 Dec) erased every unsaved 4–6 h CREST run; one finished CREST run
  only kept 2 conformers. Project rule (user, 15 Dec): each unsaved stretch may have ≤10% chance of loss (≤~18 min).
- pipe2.py splits each search into saved stages: init (embed + GFN-FF/ALPB opt, topology check) → metadynamics pieces
  of 50 ps (xtb GFN-FF/ALPB, 300 K, dt 1.0 fs, H mass 4, no SHAKE; bias kpush = f·1e-3·Nat Eh with f ∈ {3, 1.5,
  0.75}, alpha ∈ {1.3, 0.78} cycled; each piece continues from the previous geometry and velocities) → after each
  piece, ≤120 evenly spaced snapshots optimised with xtb GFN-FF/ALPB and reduced with CREGEN (10 kcal/mol window)
  → final CREGEN over all pieces, contacts, and GFN-FF Hessian RRHO free energies at 240 K for the 20 lowest
  conformers. Total MTD time 450 ps per run at L=12 (as CREST --squick --len x0.3), each stage ≤ ~12 min.
- Checkpoints (ck/<run>/: state.json, cur.xyz, mdrestart, opt_k.xyz.gz) are pushed every 30 min by pusher.sh.
- Saved from the killed CREST runs (harvest.py): their complete 75-ps CREST MTD trajectories became finished pieces
  of 4 runs (6, 5, 5 and 2 pieces). Their bias settings are CREST's own; noted in state.json.
- Fixes found while building it: the static CREST binary needs OPENBLAS_CORETYPE=Haswell on AVX-512 hosts; xtb
  --metadyn segfaults if a gfnff_topo from an optimisation is present; with GFN-FF xtb SHAKE finds no bonds and
  dt 1.5 fs sometimes aborts ("thermostating problem"), so dt 1.0 fs is used and short pieces are retried.
- REVIEW_overextension_15Dec item 5: analyze.py reports the signal with three weightings: Boltzmann on GFN-FF energy
  (E), on E + G_RRHO(240 K) (G, top-20 conformers), and unweighted (U). A verdict should hold in all three.

## Method
- Molecules: `build(fam, seq)` from foldscreen.py, RDKit ETKDG (random coords) + UFF pre-opt; a new embedding is
  tried if CREST reports a topology change (4th try uses `--noreftopo`). Field `tries` in each JSON.
- Sampling: CREST 3.0.2 iMTD-GC, `--gfnff --alpb <solv> -T 1 --squick --len x0.3` (75 ps per MTD instead of 250 ps;
  full length would be ~400 h of wall time for the grid on 4 cores).
- Analysis (`analyze.py`): all conformers in crest_conformers.xyz, Boltzmann weights at 240 K from GFN-FF energies,
  residue contacts |i−j| ≥ 3 with backbone atoms < 6 Å, weighted Jaccard of contact frequencies (as foldscreen/ens.py).
  Signal = mean same-sequence replicate similarity − mean different-sequence similarity.
  CLEAR+ if > 0.15, CLEAR− if < 0.05 (needs 4 sequences × 2 replicates), otherwise ambiguous.
- Grid: 4 random "apbs" sequences × 2 replicates (different embedding seeds); families mixPA_BN_one,
  phosphoramidate, aminoborane, thiazyl_phos, peptide (control); solvents ch2cl2, acetone, acetonitrile, hexane.
  All L=12 conditions run before any L=20.

## Fixes from REVIEW_14Dec.md (container 1 section), applied 14 Dec 17:30
1. Short search: only CLEAR+ / CLEAR− verdicts are trusted; 2 replicates per sequence kept. Gate before L=20:
   `gate.py` (called through `crest_gate.sh`, installed at the CREST path) waits until no L=12 run is live; if every
   finished L=12 condition is "ambiguous", L=20 runs use `--len x1`, else x0.3. The decision is in `len_L20.txt`;
   each L=20 work dir records the arguments used. No finished work was restarted.
2. Scope of any result: ALPB solvents are 298 K stand-ins (none is NH3, H2S or SO2), and the energies are GFN-FF
   electronic energies with no conformer entropy. A fold signal here means "possible in principle" for that backbone,
   not a prediction for a given nova solvent.

## Results
(table from `python analyze.py` goes here as conditions finish)

## 16 Dec 08:50 UTC (container 8): every CLEAR- verdict so far is VOID
The mPE positive control failed with the original sampler (container 1) and again with the frame-checked sampler
(container 8, res_ctrl8/: lowest-E helix contacts 0/3/0/2 of 6, replicates dissimilar). But a built mPE helix optimised
with the same GFN-FF/ALPB(acetonitrile) is up to 59 kJ/mol BELOW the lowest of the 205 minima the MTD found (helix8.json,
ws8-fold-b). So the model favours the fold and the 450 ps MTD never reaches it. A CLEAR- verdict (aminoborane acetone and
acetonitrile, and any others) therefore means only "not found by this sampler", not "no sequence control". The screen
is being replaced by built-fold scoring: G(best built fold) - G(MTD minima), per sequence (fold8.py, container 8).

## 16 Dec 11:00 UTC (container 8): method verdict on built-fold scoring
GFN-FF/ALPB with harmonic-type RRHO cannot resolve folding free energies here: the error bar is larger than the signal.
Even after a fold-restrained local search, 4 built mPE helices differ by ~35 kJ/mol in E and G (local8.json, one non-minimum
excluded); the gaps in question are 10-20 kJ/mol. Every earlier G from fold8 and rrho8 (both runs) is SUSPECT: no structure
was checked for imaginary modes, and one local8 "minimum" had three (-1440, -707, -59 cm-1). Aminoborane was NOT scored.
One last diagnostic (gdiag8: tight re-optimisation, imaginary-mode check, GFN2 energies, mRRHO with a 100 cm-1 cutoff)
decides whether this route is fixable; see HANDOFF_C8.md on ws8-fold-b.
- 22 Dec (container 8), gdiag8 outcome: with tight re-optimisation (no imaginary modes), GFN2 single points and mRRHO
  (50 and 100 cm-1), the spread within 4 built mPE helices stays ~50 kJ/mol in every measure, larger than the helix-vs-MTD
  gaps (-18 to -55 kJ/mol). Built-fold scoring is not fixable this way. The folding question needs a different method
  (see HANDOFF_C8.md: population-based enhanced-sampling MD with a validated potential).
- 22 Dec (container 8), step 1 of PLAN_METHOD.md: built mPE helices MELT in unbiased GFN-FF/ALPB(acetonitrile) MD at 298 K (3 of 3
  full 500-ps runs, 0% folded in the last 250 ps; a 4th ended at 43 ps on a bond check). A closely related mPE folds in experiment. So GFN-FF/ALPB fails its
  positive control, and fold verdicts built on its minima, for any family, should not be read as evidence about folding.
