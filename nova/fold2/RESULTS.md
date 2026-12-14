# WS1 fold control (nova/fold2): do the letters determine the fold?

Status 14 Dec 17:30 UTC: running. No condition finished yet (first L=12 runs take 2–3 h each with re-iterations).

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
