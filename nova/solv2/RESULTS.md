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

## HF barriers: PROVISIONAL, no verdicts yet (corrected 22 Dec)
**Correction.** All TS searches of 15-16 Dec stopped at the 80-step limit ("Maximum iterations reached"), and the code
accepted them as converged. The barriers and the "fails in liquid HF" verdicts for P-O-C and B-N given here before are
withdrawn. Old JSONs are in ts2/ts/unconverged/. The Hessians themselves are sound (each at one geometry, checked).

| Run | Gradient at step 80, rms/max (a.u.) | Imaginary modes | Unconverged value (kJ/mol) | Status |
|---|---|---|---|---|
| HF_PAO (P-O-C) | 3e-5 / 8e-5 | 1 (-505 cm-1) | -7.6 vs separated; +7.7 from complex | near a TS; only the steps are above threshold |
| HF_BN (B-N) | 9e-4 / 2e-3 | 1 (-64 cm-1) | -4.0 vs separated; +85.7 from complex | not a stationary point; do not use |
| HF_PA1 (P-N) | 5e-4 / 1.4e-3 | 0 | 198 vs separated | not a stationary point; replaced by HF_PA1_v2 |
| HF_PA1_v2 (P-N, DFT-scan guess) | 9e-4 / 3e-3 | - | - | not converged |

- Fix: the search now continues in rounds of 80 steps, each from a fresh FD Hessian, and only a converged geometry gives
  a barrier. The reruns are PAUSED (22 Dec 04:37, coordinator); geometries and Hessians are saved. Minimisations are convergence-checked
  too. The P-N scan maximum (point 7) hit its own step limit, so it is only a guess.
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

## Check of the reversibility screen (HANDOFF_DETAILED 1.1b) for HF
- Direct condensation: the rule dG(solvolysis) >= gap is correct. The gap depends on length: 43.6 / 54.1 kJ/mol for
  L = 1e3 / 1e4 at 273 K (49.7 corresponds to L about 3.8e3).
- Activated monomers: "shortfall must be covered by the currency" is exact only with the released leaving group at 1 M.
  At concentration x the requirement drops by RT ln(1/x). Beyond IM2 (-50), P-O-C / B-N / P-N need x below
  6e-4 / 4e-7 / 1e-6 M. So "ruled out" should read "needs continuous leaving-group removal". Hydrolysis by the solvent is
  then a different reaction from ligation, and its barrier still decides survival.
- The HF values ignore product protonation. Methylamine (pKBH+ 10.6) is protonated in HF. With amide and amine both
  protonated (N-methylacetamide pKBH+ -0.42), amide solvolysis is 37.3 - 57.8 = **-20.5 kJ/mol**, independent of H0. Amide
  therefore fails the screen too. Sulfenamide (+34.3) also releases methylamine; it would need pKBH+ >= 13.6 to pass.
  Aqueous pK values are used on the H0 scale, so treat these as estimates.
