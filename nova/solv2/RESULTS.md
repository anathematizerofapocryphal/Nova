# WS2: link survival across solvents (nova/solv2) — interim, 14 Dec 2026

Status: solvolysis/insertion table complete (below); barriers (ts2/) and H2SO4 protonation calibration (prot2.py) running (`launch.sh`, resumable). Table: `python analyze.py` -> `solv2.json`.

## Method
- Reactions in `reactions.py`: 8 links (aminoborane B–N, phosphoramidate P–N and P–O–C, phosphazene P=N–P, sulfamide
  S–N, thiazyl S=N as sulfur diimide CN=S=NC, amide and urea controls) × solvents H2SO4, HF, H2S, HCN, formamide, N2H4
  (solvolysis X–Y + H–Z -> X–Z + H–Y; thiazyl: H–Z addition across S=N) and SO2, CO2 (insertion into backbone bonds and
  N–H, metathesis, Lewis adducts). NH3 is container 0's.
- Composite: GFN2-xTB geometry + RRHO at the solvent's T; B3LYP-D3BJ/def2-TZVP gas + IEF-PCM(def2-SVP, solvent eps);
  solutes 1 M, solvent as pure liquid via its vapour pressure. Neutral species only.
- Caveat: Pvap of 100% H2SO4 taken as 1e-9 bar (literature ~1e-10 to 1e-8): ±6 kJ/mol on every H2SO4 entry.

## Table: dG (kJ/mol, 1 M, solvent as pure liquid, each solvent at its own T), B3LYP-D3BJ/TZVP//GFN2 + PCM
T: H2SO4 298, HF 273, H2S 200, HCN 280, HCONH2 298, N2H4 298, SO2 240, CO2 240 K. Protic rows: X–Y + H–Z -> X–Z + H–Y
(thiazyl: H–Z addition across S=N). "+H+" = with literature leaving-group protonation (see below). Aprotic rows are
labelled [reaction]. Verdict rule: > +40 safe, 0 to +40 marginal, < 0 downhill (then kinetics decide).
```
linkage                                     H2SO4 H2SO4+H+       HF    HF+H+      H2S      HCN   HCONH2     N2H4      SO2      CO2
aminoborane B-N                                27     -102      -34     -169       47       50       27       -8        .        .
phosphoramidate P-N                            38      -91      -49     -183       24       39       38        6        .        .
phosphazene P=N-P                             -32     -169      -22     -164       45       47       72       32        .        .
sulfamide S-N                                  93      -36       10     -125       26       46       47       -9        .        .
phosphoramidate P-O-C                          37      -20      -35     -104       46       49       47       20        .        .
amide (control)                                89      -40       37      -97       59       70       50       -9        .        .
urea (control)                                 64      -65       18     -117       38       26       28      -11        .        .
thiazyl S=N                                    45        .        9        .       -0       57       79       31        .        .
aminoborane B-N [insert B-N]                    .        .        .        .        .        .        .        .       28       24
aminoborane B-N [carbamic N-H]                  .        .        .        .        .        .        .        .        .       60
phosphoramidate P-N [insert P-N]                .        .        .        .        .        .        .        .       19       15
phosphoramidate P-N [carbamic N-H]              .        .        .        .        .        .        .        .        .       36
phosphoramidate P-O-C [insert P-O]              .        .        .        .        .        .        .        .       46       52
phosphazene P=N-P [aza-Wittig]                  .        .        .        .        .        .        .        .        .      -72
sulfamide S-N [carbamic N-H]                    .        .        .        .        .        .        .        .        .       47
thiazyl S=N [metathesis]                        .        .        .        .        .        .        .        .      -48       -2
amide (control) [carbamic N-H]                  .        .        .        .        .        .        .        .        .       61
urea (control) [carbamic N-H]                   .        .        .        .        .        .        .        .        .       28
ref MeNH2 [carbamic N-H]                        .        .        .        .        .        .        .        .        .        2
aminoborane B-N [Lewis adduct N]                .        .        .        .        .        .        .        .        7        .
phosphoramidate P-N [N-H insert]                .        .        .        .        .        .        .        .       47        .
phosphazene P=N-P [metathesis]                  .        .        .        .        .        .        .        .     -129        .
phosphazene P=N-P [Lewis adduct N]              .        .        .        .        .        .        .        .        7        .
sulfamide S-N [insert S-N]                      .        .        .        .        .        .        .        .       90        .
amide (control) [N-H insert]                    .        .        .        .        .        .        .        .       71        .
urea (control) [N-H insert]                     .        .        .        .        .        .        .        .       69        .
ref Me3N [Lewis adduct N]                       .        .        .        .        .        .        .        .      -51        .
```
Reading (interim, barriers pending):
- No link survives superacid thermodynamically once the amine leaving group is protonated (H2SO4+H+, HF+H+ all
  < −20). Even neutral, HF cleaves P–N, P–O–C and B–N (−34 to −49). Acid phases must rely on kinetics, or
  hold no N-linked backbone.
- H2S (200 K) and HCN (280 K): every link is uphill, +24 to +72 (thiazyl in H2S ~0). By thermodynamics these
  are the most benign protic media for every backbone (HCN caveat: oligomerisation, below).
- Formamide: all links +27 to +79, safe or marginal. N2H4: amide, urea, sulfamide and B–N are slightly downhill
  (−8 to −11); phosphazene (+32) and P–O–C (+20) hold.
- SO2: phosphazene metathesis to phosphine oxide + MeN=S=O is −129 and thiazyl metathesis −48, so P=N and S=N
  backbones are not compatible with liquid SO2. B–N, P–N, P–O–C and S–N insertions are uphill (+19 to +90).
- CO2: phosphazene aza-Wittig is −72, so P=N is incompatible with CO2. The other links are uphill (+15 to +61).
  MeNH2 carbamic acid is +2, and neutral rows underestimate salt formation.
- Phosphazene is the opposite of the others: the most robust in protic HF/HCN/H2S/formamide, the worst in
  SO2/CO2.

## Leaving-group protonation in H2SO4 and HF (columns "H2SO4+H+", "HF+H+")
Not computed. dG_prot = 2.303RT(H0 − pK_BH+), H0 = −12.0 (100% H2SO4), −15.1 (anhydrous HF), error ±1 pK
(±5.7 kJ/mol at 298 K, ±5.2 at 273 K). pK_BH+: CH3NH2 10.64 (CRC Handbook); CH3OH −2.05 (Perdoncin & Scorrano,
JACS 1977, 99, 6983); Me3P=NH ≥ 12 (no aqueous value; P1 phosphazene bases have pKa(MeCN) ~24–27, Schwesinger et al.,
Liebigs Ann. 1996, 1055), so it is a lower bound. Protonating the amine leaving group makes every N-link solvolysis in
these acids strongly downhill thermodynamically (about −130 kJ/mol in H2SO4), so survival there is a question of kinetics.
Caveat (review 15 Dec): amines are not Hammett bases, so the H0 scale does not strictly apply to them. The margin
(pK_BH+ − H0 > 20 units) is so large that "fully protonated" is safe; the exact kJ/mol values are approximate.

## Link protonation in H2SO4
- First run (absolute scheme L·H2SO4 + (H2SO4)2 -> LH+·H2SO4 + HSO4−·H2SO4): DISCARDED. Calibration failed: water
  +101 (expected −59), acetone +37 (−27), nitrobenzene +104 (−3) kJ/mol. Causes: the proton transferred in several
  "neutral" complexes, and HSO4− was under-solvated. Raw output is kept in `protonation/` and `protonation.json` for
  the record only.
- Now (`prot2.py`): relative scheme BH+(S)3 + Ref(S)3 -> B(S)3 + RefH+(S)3, with S = H2SO4, so HSO4− never appears.
  Neutral clusters with a protonated site are rejected. Step 1 is the pairwise calibration on water (−1.74),
  acetone (−7.2), nitrobenzene (−11.38), N-methylacetamide (−0.42) and 1,3-dimethylurea (~0.1). Go criterion: every
  pairwise |error| ≤ 15 kJ/mol. If it fails, re-optimise at B3LYP-D3/def2-SVP+PCM once and re-test. If it still fails,
  report link protonation as "not computable" and use literature amide/urea values. Result -> `prot2_calib.json`.

## Review of 14 Dec (REVIEW_14Dec.md, container 2 section): how each point is handled
1. Product protonation in H2SO4/HF: handled by the literature column above, not by clusters. The coordinator chose
   literature pK_BH+ over computing it (the cluster calibration had failed). For the leaving group CH3NH2 it adds
   about −129 (H2SO4) and −145 (HF) kJ/mol, so N-link "uphill" entries in these acids are NOT evidence of
   survival. In N2H4 (basic) the acidic products (sulfamide/phosphoramide N–H, pKa roughly 10–20) would be partly
   deprotonated, which makes N2H4 solvolysis more downhill than shown. Not quantified: no reliable acidity
   function for N2H4.
2. 100% H2SO4 is the OPTIMISTIC case. Not in the reaction list: oxidation by H2SO4 (S–H, S=N and P–H to higher
   oxidation states, releasing SO2), sulfonation, dehydration, and protodeboronation / P–C cleavage. Real
   Venus-type acid holds 2–25% water, which opens hydrolysis (see the trace-water item).
3. CO2: real amines + CO2 give 2:1 ammonium carbamate salts, which often precipitate, not neutral carbamic acids.
   The neutral carbamic-acid rows UNDERESTIMATE how far reaction goes, so treat them as a lower bound on uptake.
4. HCN: amines released by solvolysis catalyse HCN oligomerisation (to diaminomaleonitrile and adenine-type
   products), so neat HCN is not stable in contact with these products, whatever the link's own dG.
5. Thermodynamics only. `solv2.json` now has a verdict per cell: dG > +40 kJ/mol = safe; 0 to +40 = marginal;
   < 0 = downhill, where survival depends on the barrier (task 3), and "downhill" does not mean fast.

## H2SO4 link protonation: calibration step (prot2.py), 14 Dec ~23:40 UTC
Pairwise test AH+(S)3 + B(S)3 -> A(S)3 + BH+(S)3 at GFN2 geometries (kJ/mol, calc vs expected from literature pK_BH+):
water->acetone −27 vs +31 (err −58); water->NMA −118 vs −8 (−110); water->DMU −117 vs −11 (−107);
acetone->NMA −91 vs −39 (−53); acetone->DMU −91 vs −42 (−49); NMA->DMU +0.7 vs −3.0 (+3.7). Nitrobenzene unfinished.
FAILS the ≤15 kJ/mol criterion (only the amide/urea pair passes). Per protocol, all 10 clusters are being
re-optimised once at B3LYP-D3BJ/def2-SVP+PCM (prot2_reopt.py -> prot2_svp/, prot2_calib_svp.json). If that also
fails, link protonation in H2SO4 will be reported as "not computable", with literature amide/urea pK_BH+ only.

## Checkpointing (coordinator rule, 14 Dec): every run saves progress at least every 15 min
- DFT TS searches (ts2/ts_opt.py): finite-difference Hessians save every displacement gradient (fd_0/, fd_final/)
  with the reference geometry fixed, so finished displacements are skipped on restart. geomeTRIC writes each step;
  a restart continues from the last frame with the saved Hessian (file:hess0.txt). The final Hessian is our own
  checkpointed FD, which also counts imaginary modes. SCF chkfile.
- Cluster re-optimisations (prot2_reopt.py): resume from the last geomeTRIC frame; SCF chkfile.
- Single-point DFT (prot2.py dft): each SCF saves a chkfile every cycle and each finished energy goes to JSON.
- Main solvolysis queue: finished. The xTB steps are short (< 15 min) and skipped when done.
- Restarts so far did not wipe the local disk, so checkpoints stay local. Results are pushed at every check.

## HF barriers: 15-16 Dec runs WITHDRAWN, new runs prepared but paused (22 Dec 04:46)
None of the 15-16 Dec TS searches converged (80-step limit accepted as converged), and a bond check shows that none was on
the intended reaction path. No barrier or verdict from them stands; JSONs are in ts2/ts/unconverged/.

| Run | What the final geometry really is |
|---|---|
| HF_PAO (P-O-C) | the unreacted complex (F-P 4.29 A, P-O 1.64 A); the -505 cm-1 mode is not bond breaking |
| HF_PA1, HF_PA1_v2 (P-N) | the wrong molecule: the restrained xTB step moved a methyl from N to P and formed an N-O bond |
| HF_BN (B-N) | the separated product side (F-B 1.38 A, B...N 3.17 A), not a TS |

- New runs (ts2/guess2.py, ts2/ts3.py): model COP(=O)(OC)NC, the true phosphoramidate, for both P-N (HF_PN2) and P-O-C
  (HF_POC2). 16 of 16 bond-checked xTB scans go from the right reactant to the right product. A TS is accepted only if it
  converged, has one imaginary mode, and minimises to the reactant on one side and to something else on the other.
- B-N needs no TS search. Its converged minimum is the HF adduct Me2B(F)-NH2Me (B-N intact, 1.63 A), at -89.6 kJ/mol
  vs separated reactants. Products lie at -34.1, so losing the amine costs about +56 kJ/mol. Dative B-N bonds normally
  break without an extra intrinsic barrier, so B-N **probably fails in HF** (needs 134-144). Estimate, not a computed barrier.
- Pass/fail threshold for HF at 273.15 K: G_dec >= 134 / 139 / 144 kJ/mol for L = 1e3 / 1e4 / 1e5 (cellmodels/copycycle.req). A link passes HF only if its intrinsic barrier (from the pre-complex) clears this.

## P-N discrepancy with nova/solvolysis: resolved (22 Dec)
Not an error: the two screens use different compounds. Shared species have identical energies, and amide (+37.3) and B-N
(-34) agree between the screens.

| HF, 273 K, kJ/mol | Model | dE | dRRHO | dPCM | dG |
|---|---|---|---|---|---|
| here, "phosphoramidate P-N" | CP(=O)(OC)NC, a **phosphonamidate** (P-CH3) | -47.2 | -2.0 | -8.3 | -48.7 |
| nova/solvolysis | COP(=O)(OC)NC, a true **phosphoramidate** (P-OCH3) | -29.8 | -0.9 | -9.7 | -31.6 |

The 17 kJ/mol gap is electronic (P-CH3 vs P-OCH3). Use -31.6 for a phosphoramidate backbone. The same applies to P-O-C:
-35 here is the P-methyl compound CP(=O)(NC)OC; -17 there is trimethyl phosphate. The P-N and P-O-C rows above should be
read as P-methyl models in every solvent.

## Reversibility screen (HANDOFF_DETAILED 1.1b): retracted by the coordinator, 22 Dec
It applies only to uncatalysed, unactivated condensation. It rules nothing out for catalysed or activated ligation, where
the solvolysis barrier decides. One point from the check still stands: the HF values ignore product protonation. With
amide and methylamine both protonated (pKBH+ -0.42 and 10.6), amide solvolysis is 37.3 - 57.8 = about -20 kJ/mol, so
amide is not thermodynamically safe in HF either (estimate: aqueous pK values on the H0 scale). Its barrier would decide.
