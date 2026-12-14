# WS2: link survival across solvents (nova/solv2) — interim, 14 Dec 2026

Status: solvolysis/insertion DFT queue running (`launch.sh`, resumable). Table: `python analyze.py` -> `solv2.json`.

## Method
- Reactions in `reactions.py`: 8 links (aminoborane B–N, phosphoramidate P–N and P–O–C, phosphazene P=N–P, sulfamide
  S–N, thiazyl S=N as sulfur diimide CN=S=NC, amide and urea controls) × solvents H2SO4, HF, H2S, HCN, formamide, N2H4
  (solvolysis X–Y + H–Z -> X–Z + H–Y; thiazyl: H–Z addition across S=N) and SO2, CO2 (insertion into backbone bonds and
  N–H, metathesis, Lewis adducts). NH3 is container 0's.
- Composite: GFN2-xTB geometry + RRHO at the solvent's T; B3LYP-D3BJ/def2-TZVP gas + IEF-PCM(def2-SVP, solvent eps);
  solutes 1 M, solvent as pure liquid via its vapour pressure. Neutral species only.
- Caveat: Pvap of 100% H2SO4 taken as 1e-9 bar (literature ~1e-10 to 1e-8): ±6 kJ/mol on every H2SO4 entry.

## Leaving-group protonation in H2SO4 and HF (columns "H2SO4+H+", "HF+H+")
Not computed. dG_prot = 2.303RT(H0 − pK_BH+), H0 = −12.0 (100% H2SO4), −15.1 (anhydrous HF), error ±1 pK
(±5.7 kJ/mol at 298 K, ±5.2 at 273 K). pK_BH+: CH3NH2 10.64 (CRC Handbook); CH3OH −2.05 (Perdoncin & Scorrano,
JACS 1977, 99, 6983); Me3P=NH ≥ 12 (no aqueous value; P1 phosphazene bases have pKa(MeCN) ~24–27, Schwesinger et al.,
Liebigs Ann. 1996, 1055), so it is a lower bound. Protonating the amine leaving group makes every N-link solvolysis in
these acids strongly downhill thermodynamically (about −130 kJ/mol in H2SO4), so survival there is a question of kinetics.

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
