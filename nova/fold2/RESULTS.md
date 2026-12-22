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

### Failed runs (counted as missing; no replacement sequences)
Rule (same in container 8): a run whose MD or snapshot opts fail after ≥60% of its total time is finalised from the pieces it already has (`short` in the state). Earlier failures get one retry pass; if a run fails again, it counts as missing.
- aminoborane L12 ch2cl2 apsbbbpbbspa_r0: md-fail at piece 5, after a retry. Missing.
- aminoborane L12 ch2cl2 pbabapassppp_r1: opt-fail 13 (~375 ps sampled). The chain broke during MD, so every frame fails topo_ok. Finalised short (n=46) with the opt-fail 60% rule (61d37a2).
- aminoborane L12 ch2cl2 pbpsbpbbabaa_r0: opt-fail 10 (~300 ps sampled). Same cause; finalised short (n=2).
Every conformer saved in the aminoborane checkpoints passes topo_ok (container 8 checked), so the finished results are clean.

Interim (container 8, its own analyze.py run, 15 Dec 14:18): aminoborane L12 acetone, 8/8 runs at 450 ps, CLEAR (no sequence control): signal −0.04 / −0.02 / +0.03 (E/G/U). It will be re-checked here once ws8-fold-b res2 is merged.

mixPA_BN_one L12 (15 Dec 15:05, res2 here, 8/8 runs each, 450 ps):
| solvent | E signal | G signal | U signal | verdict |
|---|---|---|---|---|
| acetone | +0.08 (ambiguous) | +0.04 | +0.01 | CLEAR- under G and U; ambiguous under E |
| acetonitrile | +0.03 | +0.02 | −0.04 | CLEAR- (no sequence control) |
ch2cl2 has 2 sequences / 4 runs so far; the rest are in ws8-fold-b res2 or still running.
Interim (container 8, 15 Dec 18:16): aminoborane L12 acetonitrile, 8/8 runs at 450 ps, CLEAR- (signal −0.04 / +0.01 / +0.03, E/G/U). To be re-checked here once ws8-fold-b res2 is merged.

## Positive control: mPE 12-mer, acetonitrile (15–16 Dec; partial and failed)
Oligo(m-phenylene ethynylene) 12-mer with 2-methoxyethyl esters, pipe2 settings (25 ps pieces, 25 opts/piece), 4 replicates. Every replicate died before 450 ps, at 50–225 ps. Snapshot opts stopped converging: the metadynamics bias (kpush scaled by atom count, 302 atoms) detaches atoms ("no bond partners for atom 89"), and the GFN-FF topology then breaks. A gas-phase pre-opt fallback did not rescue it. From the intact conformers saved so far (`ctrl_an.py`):
| rep | ps | conformers | i/i+6 contacts in lowest-E (full helix = 6) |
|---|---|---|---|
| r0 | 175 | 39 | 2 |
| r1 | 50 | 21 | 1 |
| r2 | 100 | 48 | 2 |
| r3 | 225 | 47 | 1 |
Replicate similarity (240 K weighted Jaccard): 0.00–0.08, except r0–r3 at 0.53. **The sampler neither found the known helix nor reproduced one fold across replicates.** So the L12 CLEAR- verdicts mean "not detectable with this sampler", not "no sequence control". Before L20: cap kpush (do not scale it with atom count), check that every frame stays intact, and rerun the control.

**Correction and update, 22 Dec.** The cause given above (bias scaled by atom count) was a hypothesis, and it is not confirmed. Bonds do break during the biased MD, but container 8's diag8 (ws8-fold-b, 16 Dec; 8 x 25 ps per variant, plus a shorter first run) saw about one break in both the uncapped and the 100-atom-capped variants, which is too few to tell them apart. The NATCAP = 200 cap in pipe2 is therefore untested as a fix; the per-frame integrity check is the part known to help.
Container 8 also reran this control with the frame check: 3 of 4 replicates finished (450–470 ps, intact), and the lowest-energy conformers have 3, 0 and 2 of the 6 helix contacts (r1/r2/r3, re-read here from res_ctrl8). So the sampler misses the known helix even when nothing breaks. In its gdiag8 test, a built helix scored below every MTD minimum in all six energy measures, though the spread among built helices (~50 kJ/mol) was as large as the gaps. That points to sampling as at least part of the problem.
**Consequence:** no L12 verdict in this file, CLEAR- or otherwise, is evidence about sequence control.
