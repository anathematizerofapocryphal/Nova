# Foldscreen findings (running log)

## Stage A, polar solvent (acetonitrile ~ NH3 proxy), 8-mers, the same 6 random sequences in every family
### 1. Fold-level score (analyze.py): does the fold change with sequence, and how firmly is it held?
- Trade-off:
  - Backbones that bind themselves strongly fold firmly, but the sequence controls the fold less:
    - silazane: gap 47 kJ/mol, 4/6 distinct folds;
    - urea: gap 37, 4/6;
    - aminoborane: gap 32, 4/6, sequence distance 0.43.
  - Floppy, weakly polar backbones respond to the sequence but are held weakly:
    - siloxane: gap 13;
    - silane: gap 12;
    - germane: gap 7;
    - carbosilane: gap 6, almost no contacts.
  - Aminoalane hardly folds (gap 2.4). This may be a GFN-FF artefact for Al-N; check with DFT/xTB.
- Balanced:
  - phosphazene: 6/6 distinct, gap 26, distance 0.63;
  - peptoid: 6/6, gap 17;
  - peptide (reference): 5/6, gap 24;
  - amidine: 5/6, gap 25.
- Isocyanide: one rigid helix for every sequence (no competing fold found).

### 2. Display score (display.py; prompted by the user's question "does the same shape matter if the functional groups differ?")
Per fold: functional atoms of different letters within 5 A; polar triples (p/b/s on 3 residues, all within 6.5 A) =
possible multi-group active sites; distinct site geometries per family (letter types + 1-A distance bins).
```
family                 solvent      tag       n  pairs<5A polar<5A sites/seq  distinct-site-geometries  mean gap
aminoborane            acetonitrile -         6      4.7      3.2       2.3            11            26.6
germane                acetonitrile -         6      4.3      2.5       1.2             7            10.9
aminoalane             acetonitrile -         6      3.8      1.8       1.0             6             4.4
isocyanide             acetonitrile -         6      3.3      2.0       1.0             6             0.0
silane                 acetonitrile -         6      3.2      1.2       1.0             6            11.3
amidine                acetonitrile -         6      3.2      1.3       0.8             5            33.9
carbosilane            acetonitrile -         6      3.7      1.8       0.7             4             5.6
phosphazene            acetonitrile -         6      2.8      1.5       0.7             4            26.8
siloxane               acetonitrile -         6      2.7      1.3       0.7             4            12.9
peptide                acetonitrile -         6      2.7      1.8       0.5             3            27.4
peptoid                acetonitrile -         6      2.2      1.3       0.3             2            20.9
silazane               acetonitrile -         6      2.7      1.3       0.3             2            44.9
urea                   acetonitrile -         6      1.3      0.2       0.2             1            40.2
boronate               acetonitrile -         1      1.0      0.0       0.0             0            13.5
phosphonate            acetonitrile -         1      1.0      0.0       0.0             0            30.0
```
- The ranking REVERSES for several families:
  - Aminoborane ranks only middling on fold diversity, but it presents the most multi-group sites:
    2.3 per sequence and 11 distinct geometries, while keeping a 27 kJ/mol gap. That makes it the best
    scaffold-plus-display candidate so far, and it is inorganic (B-N).
  - Urea and silazane fold firmly but tuck their side groups away: their backbones bind themselves rather than
    the letters (0.2-0.3 sites per sequence).
  - Peptide, peptoid and phosphazene present few multi-group sites at length 8.
  - Isocyanide comes back as a scaffold: 1 site per sequence, 6 geometries, perfectly reproducible.
- Bias: families with one backbone atom per letter (silane, germane, isocyanide) pack their letters more densely.
  That is partly a genuine advantage (more groups per volume) and partly geometry.
- Caveats:
  - Small numbers (6 sequences).
  - Rigidity of each displayed site not yet measured; germane and aminoalane sites sit on weakly held folds.
  - Next: site rigidity from short MD at 240/300 K, and the same score for the ion, cyclic and star variants.

## Notes 22:35
- Boronate (-O-BR-O-C2H4-): weak (gap 6, 4 contacts), but 6/6 distinct folds.
- User (22:30): repeats can have many atoms (peptide = 3 chain atoms, 6 with O/H). Added six 4-chain-atom mixed
  repeats (phosphoramidate, sulfamide, borosiloxane, phosphazane-borane, aminoborane-C2, S-N-P thiazyl-phosphazene),
  queued right after the polar stage A.
- Pieces test (20-step smoke test, aminoborane + 2 Zn(NH3)2): four 2-mers gather around the Zn ions (6 contacts
  between pieces); two 4-mers stayed apart (no contacts between pieces). Full runs queued. Potential energy has no
  translational entropy, so separate pieces are FAVOURED here; a correction of ~RT ln(1 M/c) per extra piece
  (~17 kJ/mol at 1 mM, 300 K) has to be applied by hand.
- Ion runs: gaps can be huge (970 kJ/mol in one test) because alternative minima differ in Zn/NH3 placement, not
  in fold. Read the ion-run gaps as "metal binding pattern" gaps, not fold gaps.

## Stage A polar set COMPLETE (18 backbones, 22:50 UTC)
Fold score S (firmness-weighted; see analyze.py; full table in analyze_A.txt):
- phosphonate 0.70
- urea 0.64
- phosphazene 0.63
- peptide 0.57
- amidine 0.56
- silazane 0.55
- peptoid 0.48
- aminoborane 0.43
- siloxane 0.34
- ester 0.29
- vinyl 0.27
- silane 0.25
- thioether 0.12
- isocyanide 0.11
- boronate 0.08
- aminoalane 0.03
- carbosilane 0.00
- germane 0.00

Display score (display_A.txt), multi-group sites per sequence x min(1, gap/20):
- aminoborane 2.3 (11 geometries)
- isocyanide ~1.0 (rigid)
- amidine 0.8
- vinyl 0.8
- phosphazene 0.7
- germane 0.65
- silane 0.6
- peptide 0.5
- silazane 0.3
- peptoid 0.25
- urea 0.2
- ester 0
- phosphonate 0

Reading:
- The two scores pick different winners.
  - Phosphonate, urea and phosphazene make many firm, sequence-specific folds.
  - Aminoborane (B-N) makes similar folds but gathers by far the most multi-group sites.
- Phosphazene (P=N) is the only backbone in the upper group on BOTH scores. It is fully inorganic.
- Peptide (reference) is mid-pack on both. Several non-peptide chains match or beat it at length 8.
- Floppy, weakly polar backbones (Si-O, Si-Si, Ge, Si-CH2, boronate, ester, thioether) are weak on both,
  except that germane/silane/vinyl show sites (dense letters) on weakly held folds.

## Bug fixed 10 Dec 00:45: unconverged optimisations
xtb writes no xtbopt.xyz when an optimisation fails; xtb_opt then read the PREVIOUS geometry in the same work
dir together with the failed run's energy, adding fake minima (wrong energy, copied contacts). Now stale files are
deleted before each run and unconverged runs are discarded. Affected (NOT_CONVERGED ever seen): aminoborane in
CS2 (5 of 6 sequences: the absurd 560 kJ/mol gap), one phosphonate and one aminoalane sequence in acetonitrile.
Those were deleted and are being recomputed; all other results were never affected.

## Second bug + solvent-model failure (10 Dec 01:15) - CORRECTIONS
1. Torn-off atoms: validate.py found stored global minima with a broken bond:
   - urea: 3/6 folds, an N-H hydrogen thrown 5-15 A away;
   - phosphonate: 1/6, the P=O oxygen torn off;
   - phosphoramidate in CS2: 1 fold, the P=O oxygen torn off.
   Cause: torsion kicks overlap atoms, and GFN-FF then builds its topology from the bad geometry. Such
   structures can come out LOWEST in energy, so the urea and phosphonate rankings above are INVALID until rerun.
   Fix: topo_ok() rejects any minimum with a broken bond or a new heavy-atom bond (foldscreen.py, all new runs).
   - All other families had no broken global minima. Their minima LISTS (gap, pop) may still have contained
     broken structures; the FS_REP=1 replicates (new code) will show whether gaps move.
2. GFN-FF + ALPB(cs2) is unphysical:
   - Polar solutes come out solvated MORE strongly than in acetonitrile (peptide -416 vs -270 kJ/mol;
     urea -533 vs -340).
   - Phosphonate optimisations run away.
   - All CS2 runs were moved to res_bad/ and dropped. Hexane is the nonpolar case.
   - The ch2cl2 (H2S proxy) and acetone (SO2 proxy) solvation energies are in line with the other solvents
     and are kept.
- aminoalane rerun with both fixes: still barely folds (gap 4.4, pop300 0.46). The weak result is real, not a bug.
- ROOT CAUSE of torn-off atoms (01:40): useRandomCoords embeddings leave some bonds stretched (urea backbone N-H
  1.41 A); GFN-FF omits the bond from its topology and the atom drifts off during optimisation. New
  good_starts(): standard ETKDG first, UFF clean-up, only starts passing topo_ok. Urea's 3 missing sequences
  requeued. The FS_REP=1 replicates (new code throughout) double as a consistency check of all earlier runs.
- H2S proxy (ch2cl2), phosphazene: gap 28, 5/6 folds, pairD 0.51 (acetonitrile: 26, 6/6, 0.63).

## Corrected polar-solvent ranking (10 Dec ~02:30; analyze_A.txt; all validated with validate.py)
- Phosphonate, clean rerun: gap 11, 4.7 contacts, S 0.35. Its earlier first place came from a fold with a
  torn-off P=O oxygen.
- Urea: only 3/6 sequences so far (S 0.74 on n=3); the other three are requeued with good_starts().
- Fold score S:
  - S-N-P (thiazyl_phos) 0.69
  - phosphazane-borane 0.66
  - phosphoramidate 0.63
  - P=N 0.63
  - peptide 0.57
  - amidine 0.56
  - silazane 0.55
  - sulfamide 0.49
  - peptoid 0.48
  - borosiloxane 0.45
  - B-N 0.43
  - (then phosphonate, siloxane, ester, vinyl, silane and the rest)
- H2S proxy (ch2cl2):
  - P=N: gap 28, distance 0.51.
  - B-N: 5.5 sites per sequence, 28 site geometries, gap 23. Best site display of any run.
  - Phosphoramidate: gap 34, distance 0.66, 0.3 sites. Its folds are unchanged from the polar solvent.

## H2S (ch2cl2) and SO2 (acetone) proxy runs, 10 Dec ~02:40 UTC (all 0/6 topology changes)
| family | solvent | gap kJ/mol | distinct/6 | pairD | sites/seq | site geometries |
| peptide | H2S | 6.0 | 4 | 0.61 | 0.5 | 3 |
| urea | H2S | 31.7 | 6 | 0.62 | 0.5 | 3 |  (all 6 seqs converge after the gfnff_topo fix)
| phosphonate | H2S | 24.0 | 6 | 0.72 | 0.5 | 3 |
| P=N | SO2 | 31.3 | 6 | 0.64 | 1.0 | 5 |
| B-N | SO2 | 22.4 | 3 | 0.38 | 1.8 | 8 |
| phosphoramidate | SO2 | 52.3 | 5 | 0.67 | 0.7 | 4 |
- Firmness rises in both inorganic-solvent proxies for most backbones (peptide is the exception: gap 6 in H2S).
  It is backbone-specific, not organic vs inorganic (urea 32).
- The firm-vs-display trade-off holds in every solvent: phosphoramidate in SO2 is the firmest sequence-controlled
  case (52 kJ/mol, 5 distinct) but shows 0.7 sites/seq. B-N in the H2S proxy is still the only run with many
  sites (5.5/seq, 28 geometries); in SO2 it loses both sites (1.8) and sequence control (3 distinct).
- Supports the mixed design: a firm phosphoramidate/P=N frame + B-N segments that carry the sites, in an
  H2S-like solvent. Next foldscreen addition: a block copolymer family (P-N frame + B-N site loop) to test it.

## Mixed backbones in the H2S proxy (ch2cl2), 10 Dec ~04:40 UTC (all 0/6 topology changes)
| family | gap | distinct/6 | pairD | sites/seq | site geometries |
| mixPA_BN_ends (PA PA BN BN BN BN PA PA) | 70.4 | 4 | 0.47 | 2.5 | 14 |
| mixPA_BN_alt (PA BN PA BN ...) | 50.0 | 4 | 0.46 | 2.3 | 13 |
| mixPN_BN_alt | 40.9 | 5 | 0.44 | 2.2 | 13 |
| mixPN_BN_ends | 37.5 | 4 | 0.46 | 1.8 | 10 |
| parents: B-N 23 / - / - / 5.5 / 28;  P=N 28 / - / - / 1.0 / 6;  phosphoramidate 34 / - / - / 0.3 / 2 |
- Every mix is firmer than both parents (38-70 vs 23-34 kJ/mol) and shows 2-8x the sites of its frame parent.
  It is the first partial escape from the firm-vs-display trade-off.
- Cost: sequence control drops to the middle (4-5 distinct folds, pairD 0.44-0.47; B-N alone 0.5+, P=N 0.51).
- Interpretation: the B-N N+/B- dipoles pair with the P=O / P=N dipoles of the frame (more contacts: 9-11 vs 6-8),
  which stiffens the whole chain but makes the backbone, not the letters, choose more of the fold.
- Next: acetonitrile runs (queued), and a version with fewer frame units (e.g. 'ABBBBBBA') to give the letters more say.
- (05:20) mixPA_BN_caps (PA + 6 B-N + PA), H2S proxy: gap 101 kJ/mol, 3 distinct, pairD 0.31, contacts 11.7,
  sites 3.5/seq (18 geometries); 0/6 topology changes. HYPOTHESIS FALSIFIED: fewer frame units did not hand
  control back to the letters - two end caps on a B-N stretch lock it harder than anything so far (pure B-N 23).
  Likely the terminal P=O groups clamp the N+-H ends of the B-N stretch (a 'staple'), giving one dominant
  backbone fold. Sites stay high, so this is a strong, uniform scaffold; sequence control must come elsewhere
  (longer chains, or letters that compete with the clamp). Acetonitrile mixes: PN_ends 34/4/0.42, PA_ends 47/4/0.47.
- (05:35) mixPA_BN_one (B B B PA B B B B), H2S proxy: gap 48.1, 6/6 distinct, pairD 0.58, contacts 8.0,
  sites 2.8/seq (16 geometries); 0/6 topology changes. BEST BALANCE SO FAR: twice B-N's firmness (23), full
  sequence control, half of B-N's sites and 9x phosphoramidate's. A single frame unit stiffens without clamping;
  two end caps clamp. Queued: replicate seed, SO2 + acetonitrile, P=N version, frame unit at positions 1 and 5.

## Mutational robustness test and a convergence warning (13 Dec)
Test: all 24 single-letter variants of absbspaa, mixPA_BN_one, ch2cl2 (H2S stand-in), NBH=60. Each variant's lowest-energy contact map was compared with the original's by Jaccard similarity.
- **Variants vs original:** mean J 0.51; 12 of 24 at J ≥ 0.5.
- **Unrelated seed-0 sequences:** mean J 0.42; 6 of 15 pairs above 0.5.
- **Same sequence, different search seed (FS_REP=1 replicate):** J 0.36–0.60, mean about 0.46; absbspaa itself 0.43. Gap also moved, from 61 to 26 kJ/mol.

**Conclusion:** at NBH=60 with 4 starts, the global minimum of these 8-mers is not reproducible. The robustness test sits under the search-noise floor. The "distinct folds" counts and pairD in earlier tables are probably inflated by search noise, because unrelated sequences (J 0.42) look about as different as replicates (J 0.46). Treat fold-diversity claims as unconfirmed until a convergence check is done. Gap and site counts are less affected, but replicate gaps still vary by about 2×.

Queued: an NBH=150 convergence test (FS_TAG _n150wt with 4 replicates of 3 sequences, and _n150mut with 24 variants × 2 replicates).
- **NBH=150 result (13 Dec, 20:45 UTC).** 4 replicates of 3 sequences. Pairwise J between replicates was 0.30–0.78, mean about 0.54 (vs about 0.46 at NBH=60). Gaps varied 2–5× (absbspaa 24–55, abasssba 23–116 kJ/mol). More search helps only slightly, so 8-mers seem to have many near-degenerate minima with different contact maps. With few contacts per fold, a single global-minimum map is too noisy to identify a fold.
- **Change made.** foldscreen.py (backup .bak11) now also saves `low`: every unique minimum within 20 kJ/mol of the best, as [dE, contacts], up to 40 entries. Next step: compare sequences by Boltzmann-weighted contact frequencies over these ensembles instead of the single best map. Jobs started before this edit lack `low`.
- NBH=150 variant test: 24 variants x 2 runs vs 4 runs of the original. Variant-vs-original mean J 0.52; original replicate mean 0.50; unrelated sequences (see next line).
  Unrelated sequences at NBH=150: mean J 0.57. The single-best-map metric cannot tell same sequence, single variant and unrelated sequence apart (0.50 / 0.52 / 0.57). Single-global-minimum contact maps carry essentially no sequence information for these 8-mers. Fold-diversity rankings (distinct folds, pairD) from all earlier tables are not supported. Gap and site counts need re-checking with the ensemble ('low') data.
- **Ensemble test (14 Dec, ens.py).** Boltzmann-weighted contact frequencies over all minima within 20 kJ/mol; similarity is weighted Jaccard. mixPA_BN_one, ch2cl2, NBH=60, 4 replicates × 3 sequences:
  - L=8: same sequence 0.43, different sequences 0.45, single-letter variants vs original 0.52 (original vs itself 0.42). **No sequence signal.**
  - L=12: same sequence 0.48, different sequences 0.40. **Weak signal.**
  - The weighting temperature (240, 600, 2000 K) changes nothing.
  - **Conclusion:** at L=8 the GFN-FF landscape of this backbone is effectively sequence-independent; the letters do not control the fold. All L=8 fold-diversity and robustness claims are withdrawn. Test L=20 next to see whether the sequence signal grows with length.
- **L=20 test (14 Dec).** 3 sequences × 3 replicates. Ensemble similarity: same sequence 0.35, different sequences 0.34. **No signal.** Contacts per run vary 22–43 for the same sequence, so the sampling (4 starts × 60 kicks) is far from converged at L=20. With this sampler, "letters don't control the fold" cannot be separated from "the search is too weak". The foldscreen as configured cannot test sequence→fold control at any length tried (8, 12, 20). The remaining queued foldscreen jobs use the same discredited metrics and add little; a better sampler (replica exchange or much longer runs) or a different test design is needed.
