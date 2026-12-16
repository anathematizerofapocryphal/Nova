# Nova: detailed per-solvent handoff

Written 16 Dec 2026 (UTC) from the files on all 14 branches of origin (fetched 16 Dec). Main HEAD at the time of writing: f316feb5 (15 Dec 16:29). Main has NOT been updated with most later branch results, so many sources below live only on side branches.

Conventions used throughout:
- Short commit hashes are the last commit touching the cited file; dates are UTC.
- "(coordinator report, unverified)" marks numbers I could not find in the files.
- "(recomputed)" means I re-ran repo code (`nova/cellmodels/copycycle.py`, function `req()`) or the formulas with the stated parameters.
- Methods: GFN2 = GFN2-xTB (+RRHO); GFN-FF/ALPB = force field with implicit solvent (298 K stand-in parameters); DFT = B3LYP-D3BJ/def2-TZVP//GFN2 + IEF-PCM unless stated; M06-2X = M06-2X/def2-TZVP + IEF-PCM (SVP for the cavity setup); CP-MP2 = counterpoise-corrected DF-MP2/TZVP; SMD = B3LYP/def2-SVP SMD.
- Branches are not checked out locally; read with `git show origin/<branch>:<path>`. Default `git fetch origin` only fetches main; use `git fetch origin '+refs/heads/*:refs/remotes/origin/*'`.

Project goal and standing rules (from the task): design a non-water analogue of transcription and translation. An information store directs synthesis of a versatile "nova protein" (catalysis, structure, motion, self-copying). A "nova cell" does the rest and is copied at division. Complexity and self-replication matter most. Rules: water only in small amounts; focus on inorganic solvents and do not discard poorly studied ones; replication only needs to outpace planetary or climatic change; do not assume a backbone, a linear arrangement, H-bond letters or amide chains; different solvents can do different jobs.

---

## 0. Executive summary

Branches and containers: main (C0 coordination), ws0-melt, ws2-solvents (C2), ws3-readout (C3), ws4-switch (C4), ws5-cryo (C5), ws6-barriers (C6), ws7-cold (C7), ws8-fold-b (C8), ws9-sulfur (C9), ws10-readout-b (C10), ws1-fold (C1). ws0-ckpt and ws10-ckpt are checkpoint branches.

Leading designs per solvent (all computed, none experimental; confidence is low to medium everywhere):

| solvent | leading design | state |
|---|---|---|
| NH3 (240 K) | phosphoramidate / sulfamide / B-N links; Cu/Mg processive metal-ion reader; sulfonyl- or phosphoryl-imidazole currency | thermodynamics ok; link barriers (C6) partly done: sulfamide S-N shuttle 252 kJ/mol; others running |
| cold liquids (N2 77, CH4 94/111, C2H6 94/184 K) | dative B-N / Al,Ga-N,O,S,P links (HSAB letters); apolar backbones | links in window only for N2 and CH4; C2H6 184 K has no strict hit; solubility of known backbones fails except A5 phosphazene in CH4 and A2/A3/A5 in warm C2H6 |
| liquid sulfur (400-500 K) | phosphoramidate P1 (S8 letters) passes solubility (chi 0.30); P(III) and amines react with S8 thermodynamically | TS barriers pending |
| chloroaluminate / K2S5 melts | no backbone bond broke in 5 ps GFN2 MD, but Lewis-acid attack on P=O at NaAl2Cl7 | screen only |
| HF, H2SO4 | protic solvents destroy all N-linked backbones thermodynamically; HF P-O-C and B-N barriers too low | essentially ruled out for these links |
| H2S, SO2 | link thermodynamics less hostile in H2S; SO2 inserts into links | not fully ruled out; weak data |
| CO2 | carbamic acid chemistry reversible on amines; solubility fails for A1-A6 | poor |

Ruled out (with caveats): HF and H2SO4 for amine-based links (acid hydrolysis, section 2.2 and 2.5); aqueous pKa-based switches (dropped by over-extension review); Al and Zn as processive readers; neat-HF letter switches; ethane 94 K for all tested backbones.

Top open questions (details in section 5): (1) C6 link barriers in NH3 for PA1/BN2/PN1; (2) C9 TS barriers in S8; (3) folding: no sampler yet reproduces a positive control; (4) engineered low-delta backbones in cold liquids; (5) measured l12 pairs; (6) the water-poor world problem for NH3 on ice; (7) Fe/Cu(II) readout geometry.

---

## 1. Cross-cutting

### 1.1 Copy-cycle windows

Model: `nova/cellmodels/copycycle.py` (a4e1ddf7, 12-14 17:34). `req()` is a function, not a file. Parameters: cM = 0.01 M, tau_clim = 1e5 yr, Ngen = 1e3, genome L letters.
- G_lig_max = RT ln(kB T/h * cM * tg / L), tg = tau_clim * 3.156e7 s / Ngen.
- e_ok = 0.1/L; ddG_min = RT ln(3/e_ok).
- drive = RT (2 ln L + e L + ln 2); gap = drive - RT ln cM; G_dec_min = G_lig_max + gap.
- L = 3760 is the S3 genome of `network.py` (100-residue proteins, promiscuous enzymes, 8 protein letters).

Recomputed at L = 3760 (kJ/mol; recomputed by running `req()` in a scratch copy):

| solvent / T | G_lig_max (ligation barrier ceiling) | G_dec_min (link decay barrier floor) | ddG_min (reader) | drive_min |
|---|---|---|---|---|
| N2 77 K | 23.8 | 37.8 | 7.4 | 11.0 |
| CH4 / C2H6 94 K | 29.2 | 46.3 | 9.1 | 13.5 |
| CH4 111 K | 34.6 | 54.8 | 10.7 | 15.9 |
| C2H6 184 K | 58.2 | 91.6 | 17.8 | 26.4 |
| H2S 200 K | 63.3 | 99.7 | 19.3 | 28.7 |
| CO2 220 / 250 / 280 K | 69.9 / 79.6 / 89.5 | 109.8 / 125.1 / 140.4 | 21.3 / 24.2 / 27.1 | 31.6 / 35.9 / 40.2 |
| NH3 240 K | 76.4 | 120.0 | 23.2 | 34.4 |
| SO2 240 K | 76.4 | 120.0 | 23.2 | 34.4 |
| HF 273 K | 87.2 | 136.9 | 26.4 | 39.2 |
| H2SO4 298 K | 95.4 | 149.6 | 28.8 | 42.8 |
| nitrate melt 420 K | 135.6 | 212.0 | 40.6 | 60.3 |
| NaAlCl4 / NaAl2Cl7 450 K | 145.6 | 227.4 | 43.5 | 64.6 |
| S8 400 K | 129.0 | 201.7 | 38.7 | 57.4 |
| S8 500 K | 162.2 | 253.1 | 48.4 | 71.7 |

Other windows:
- HF 273 K G_dec_min for L = 1e3 / 1e4 / 1e5: 133.9 / 139.1 / 144.3 (recomputed; ws2 HANDOFF quotes 134/139/144, b61832b4).
- main RESULTS.md (f316feb5), A6/A8: link must last about 1.4 L (copy time). NH3 240 K, L = 1e4: ligation <= 74, decay >= 122 (100-yr copy) or about 101 (1-day copy), ddG >= 25, drive >= 38 kJ/mol. Drive floor rises 29 -> 47 kJ/mol for L = 1e3 -> 1e5 at 240 K; splitting the genome into 1e3-letter pieces lowers ddG to 21 and drive to 29.
- Cold liquids, L = 1e4: max ligation barrier N2 77 K 23, CH4 111 K 34, C2H6 184 K 57; link decay must be >= 38, 56, 93 kJ/mol.
- `adapt.py` (a different model; adaptive sweep (2/s) ln(2N) = 300-5,700 generations, generation time <= 0.02-30 yr; 12 scenarios): NH3 240 K ligation <= 59.1-74.3, decay >= 102.8-117.9; C2H6 184 K <= 45-57 / >= 78-90; N2 77 K <= 18-23 / >= 32-37 kJ/mol. NH3 at L = 3760 from copycycle (120.0) lies at the top of this range; both are model outputs.
- Proofreading: one stage halves ddG (NH3, L = 2-16k: 22-26 -> 11-13 kJ/mol) but raises drive to 48-58 kJ/mol.
- Network (A3 RAF): self-sustaining set at about 1.1-1.9 catalysed reactions per molecule; scenarios S1-S4 need 1,040-31,760 letters (S3: 2,320 / 3,760 / 7,360 letters for 60/100/200-residue proteins).
- Chirality (A10): phosphoramidate P is stereogenic; B-N (BH2), sulfamide and symmetric phosphazene are achiral. Selectivity needed 18-28 kJ/mol.
- Coordinator's window ranges span L = 1e3-1e5 and adapt variants, so they differ from the single L = 3760 table above (coordinator report, unverified for the ranges; the point values above are recomputed).

### 1.2 Solubility model

Flory-Huggins: chi = Vs [(d1 - d2)^2 + 2 l12 d1 d2] / RT; long chains need chi < 0.5. Critical chi_c = 0.5 (1 + 1/sqrt(r))^2: 1.244 (r = 3), 1.125 (r = 4), 0.749 (r = 20).

Hildebrand delta from cohesive energy (ws5-cryo, `tables.md`, b8d65999, 12-16 01:50):
- GFN-FF 16-molecule clusters; calibration E_coh = 0.940 E_int + 5.65 (rms 6.2 kJ/mol over 14 liquids) vs proportional E_coh = 1.082 E_int (rms 6.6). Vm = 1.784 V_vdW (rms 4.6 cm3/mol).
- Older fit on main (small liquids, E_coh 25-51 kJ/mol): 0.362 E_int + 23.5, applied 3-6x outside its range. The ws5 fit is newer and validated on polymers; main RESULTS.md (f316feb5) still quotes the older fit and "rms 1.4" for 3 polymers.

Polymer validation (ws5 tables.md; proportional fit rms 2.7 over 4 polymers, linear 3.3; main RESULTS says 1.4 with 3 polymers, written before nylon-6 finished):

| polymer | delta_calc (MPa^1/2) | delta_exp (MPa^1/2) |
|---|---|---|
| PE | 14.6 | 16.5 |
| PDMS | 15.2 | 15.0 |
| PMMA | 17.6 | 19.0 |
| nylon-6 | 20.2 | 25.0 (range 22-28) |

Polar 4-mers: tet_aminoborane 18.9; tet_mixPA_BN_one 22.4; tet_phosphazene 19.6; tet_phosphoramidate 24.1; tet_thiazyl_phos 18.6 MPa^1/2.

Apolar backbones A1-A6 (delta includes +0.84 apolar bias, +-1.5; E_int kJ/mol):

| backbone | delta | E_int |
|---|---|---|
| A1 siloxane | 17.5 | 128 |
| A2 carbosilane | 16.3 | 119 |
| A3 silane | 17.0 | 113 |
| A4 vinyl | 17.7 | 108 |
| A5 nBu-phosphazene | 15.1 | 133 |
| A6 phosphinoborane | 17.5 | 136 |

Solvent table (CoolProp; S8 estimated):

| solvent | T (K) | rho (g/cm3) | Vm (cm3/mol) | delta (MPa^1/2) |
|---|---|---|---|---|
| N2 | 77 | 0.808 | 34.7 | 11.9 |
| CH4 | 94 | 0.447 | 35.9 | 14.8 |
| CH4 | 111 | 0.423 | 37.9 | 13.9 |
| C2H6 | 94 | 0.648 | 46.4 | 19.1 |
| C2H6 | 184 | 0.545 | 55.2 | 15.5 |
| CO2 | 220 | 1.166 | 37.7 | 18.8 |
| CO2 | 250 | 1.046 | 42.1 | 15.9 |
| CO2 | 280 | 0.884 | 49.8 | 11.7 |
| NH3 | 240 | 0.681 | 25.0 | 29.2 |
| S8 | 400 | 1.790 | 143.3 | 25.6 |

Titan mixtures (tables_eng.md): CH4-rich 94 K Vm 37.4 / delta 14.6; mixed 40.9 / 16.6; C2H6-rich 44.5 / 18.2.

Pinned l12 (JPL Titan report 2013, Malaska and Hodyss, task 331; OSTI etde 6626667; ws5 `lit_l12.md` 2f3964f5): aromatics in C2H6 94 K: 0.037 / -0.011 / 0.023 (benzene / naphthalene / biphenyl); CO2(s) in C2H6 0.172, in CH4 0.156, in N2 0.020-0.023. No measured kij/l12 found for the priority backbone-solvent pairs. PC-SAFT kij calibration plan (flagged): CO2-CH4 0.10, CO2-C2H6 0.126, N2-CO2 0.0015, N2-CH4 0.031.

Delta windows (chi < 0.5, Vs and delta1 from the table; recomputed; MPa^1/2):

| solvent | l12 = 0 | l12 = 0.02 / 0.023 |
|---|---|---|
| N2 77 K | 8.9-14.9 | 10.0-13.3 (0.023) |
| CH4 94 K | 11.5-18.1 | 13.0-16.0 |
| CH4 111 K | 10.4-17.4 | 11.5-15.7 |
| C2H6 94 K | 16.2-22.0 | none (needs l12 <= 0.01) |
| C2H6 184 K | 11.8-19.2 | 13.1-17.3 |
| CO2 220 K | 13.9-23.7 | none at l12 = 0.16 |
| CO2 250 K | 10.9-20.9 | none at 0.16 |
| CO2 280 K | 6.9-16.5 | none at 0.16 |

Coordinator's N2 range for r = 3 (7.6-15.7) matches l12 = 0.023 with chi_c = 1.244 (7.1-16.7 at l12 = 0).

chi for A1-A6 (l12 = 0.02 for CH4/C2H6, 0.16 for CO2, 0.02-0.10 for N2; bold = chi < 0.5):

| backbone | CH4 111 K | CH4 94 K | C2H6 94 K | C2H6 184 K | N2 77 K | CO2 250 K |
|---|---|---|---|---|---|---|
| A1 | 0.95 | 0.82 | 0.95 | 0.55 | 2.15-3.96 | 1.86 |
| A2 | 0.62 | 0.55 | 1.21 | **0.39** | 1.46-3.15 | 1.69 |
| A3 | 0.80 | 0.69 | 1.04 | **0.47** | 1.84-3.60 | 1.78 |
| A4 | 0.99 | 0.85 | 0.93 | 0.57 | 2.23-4.05 | 1.88 |
| A5 | **0.41** | **0.42** | 1.63 | **0.34** | 0.94-2.51 | 1.57 |
| A6 | 0.93 | 0.80 | 0.96 | 0.53 | 2.10-3.91 | 1.85 |

I reproduced A5 0.404 / 0.415 / 0.344, A2 0.388 and A3 0.461 (recomputed).

Engineered backbones (tables_eng.md, only 3 designs finished): reference validation rms 1.77 over 6 refs (C6F14 11.7 vs 12.1; TMS 15.2 vs 12.4; neopentane 13.8 vs 12.9; PIB 14.1 vs 16.0; PFPE 12.1 vs 12.5; fluorosilicone 22.1 vs 19.6); class corrections fluoro -0.56, silyl -2.77. Best so far siloxane:SiMe3:L4, delta 11.4, 29 vol% letter: chi N2 0.31 (marginal), CH4 94 K 0.85 (fail), CH4 111 K 0.51 (fail, margin -0.01), C2H6 94 K 4.07, C2H6 184 K 0.86, CO2 280 K 0.12. The l12 dimer table is empty (default 0.02 used).

Density/Peclet (tables.md): Pe Earth 0.16 (N2), 0.34 (CH4 94), 0.30 (CH4 111), 0.22, 0.15 (C2H6), about 0 (CO2), 0.08 (NH3), -0.11 (S8).

8-mer explicit-solvent MD (400 ps, GFN-FF, 1 seed): no folds, frozen at cryo T; aminoborane apbsapbs in LiKNO3 unstable (counted as unknown).

### 1.3 Method validation (every benchmark vs experiment found in the files)

| item | result | source |
|---|---|---|
| polymer delta, 4 polymers | rms 2.7 MPa^1/2 (table above) | ws5 tables.md b8d65999 |
| E_coh fit, 14 liquids | rms 6.2 kJ/mol | ws5 tables.md |
| Vm fit | rms 4.6 cm3/mol | ws5 tables.md |
| engineered-backbone refs | rms 1.77 MPa^1/2 (6 refs) | ws5 tables_eng.md |
| dative adducts gas dH298 | Me3N-BMe3 exp 73.6: B3LYP-D3BJ 52.0 (CP 48.8), DF-MP2 97.1 (CP 71.1), SCS-MP2 CP 51.6; Me3P-BMe3 exp 69.0: 66.6 / 63.8 / 96.3 / 70.3 / 50.8 kJ/mol. BSSE 26; CP-MP2 per-pair correction = dE(CP-MP2) - dE(B3LYP-D3); +-8 | ws7 val_mp2.txt 7fabded5 |
| py-BMe3 | 62.3 vs Brown 71.1 (-9); quin-BMe3 84.5 vs ~83 (from memory, not verified) | ws7 |
| protonation calibration, H2SO4 (M06-2X, implicit) | water->acetone calc -26.6 vs exp +31.2; water->NMA -117.9 vs -7.5; water->DMU -117.2 vs -10.5; acetone->NMA -91.3 vs -38.7; acetone->DMU -90.6 vs -41.7; NMA->DMU +0.7 vs -3.0. Max error 110 kJ/mol. FAILS the 15 kJ/mol criterion | ws2 prot2_calib.json 02dd95f4 |
| acid-switch calibration (ws4, cluster-continuum) | HF residuals +19, +5, +37, -61; H2SO4 +105, -125, -102, +123; H2S -2, +21, -19 kJ/mol. All fail; only relative schemes used | ws4 switch2/RESULTS.md df3f5777 |
| P=S bond (GFN2) | underbinds by about 45 kJ/mol per bond vs DFT | ws9 SUMMARY.md 65ba610b |
| ester ammonolysis anchors | 104-116 kJ/mol at 298 K (Griffin, Atherton, Page 2013) vs NH3 relay barriers 129-151 from acn/NOTES.md | main acn/NOTES.md 3962ab08 |
| B3LYP barriers | probably 10-20 kJ/mol low (stated in ws6 HANDOFF a897ab2c) | ws6 |
| folding positive control | FAILED (section 3) | ws1/ws8 |

### 1.4 Over-extension caveats (REVIEW_overextension_15Dec.md, 9eb3bacf, 12-15 00:46, and how each container fixed them)

| # | issue | status |
|---|---|---|
| 1 | backbone cohesion fit extrapolated | FIXED: ws5 recalibrated on polymers (section 1.2) |
| 2 | SMD CDS terms fitted at 298 K, used at 77-111 K and in S8 | qualitative only; A4 constancy numbers are semi-quantitative (SMD error 2-4 kJ/mol) |
| 3 | water k_ex Arrhenius-scaled | shown only as ranges (x10^+-2) |
| 4 | aqueous pKa used in H2S | removed in ws10 (bd25a666, newer than ws3's 6580cd48 which still has "pKa 10.3 vs 7"); relative scheme only |
| 5 | ALPB 298 K parameters as stand-ins for other temperatures | folding screen uses ch2cl2/acetone/MeCN/hexane as stand-ins; flagged |
| 6 | ideal solubility far below Tm | benzene l12 0.037 is the point to trust; C5 assumes Tm = 350 K |
| 7 | short reactive MD | only means "no fast reaction" (barrier below about 60-70 kJ/mol) |
| 8 | GFN2 Fe/Cu(II) geometries | Cu-S FIXED (cu2fix); Fe pending |
| minor | B3LYP barriers 10-20 low; H2SO4 Pvap (1e-9 bar, +-6 kJ/mol); drop regular-solution NH3 column | noted |

assumption_review_2.md (3962ab08): A1 an NH3 sea on ice dissolves 3-8 mol ice per mol NH3 (violates the water-minor rule; the lead needs a water-poor world); A2 oil does not shelter links; A3 template release limit is per-letter; A7 activated-monomer lifetime vs 40 M NH3. It also lists missed solvents (propane-butane, NH4SCN-NH3, methylamine, nitriles, formic acid azeotrope, urea / ammonium formate melts, KSCN, polysulfide, chloride eutectics, nitrate, bisulfate, SiCl4/PCl3, HCl, CS2).

---

## 2. Per-solvent sections

### 2.1 Liquid NH3 (240 K standard; warm pressurised 280-330 K ranked first in `screen/solvent_rerank_2.md`, 3962ab08)

**Properties.** delta 29.2 MPa^1/2, Vm 25.0 cm3/mol, rho 0.681 g/cm3 (240 K, section 1.2). Copy-cycle window (L = 3760): ligation <= 76.4, decay >= 120.0, ddG >= 23.2, drive >= 34.4 kJ/mol (recomputed). Risk: about 35-40 M NH3 competes as N donor (A4 notes, main RESULTS f316feb5).

**Backbone survival / link thermodynamics** (main HANDOFF, 3962ab08; B3LYP-D3BJ/TZVP + PCM(NH3), 240 K; kJ/mol at 1 M / neat NH3): BN2 +15.2 / +8.1; PN1 (P=N-P) +58.7 / +51.6; PA1 (phosphoramidate P-N) +12.1 / +5.0; PA2 +38.1 / +31.0; SA1 (sulfamide) +13.2 / +6.1; BN0 -14.1 / -21; BN1 -15.2.

**Barriers (C6, ws6-barriers; `nova/acn/ts_opt.py`; B3LYP-D3BJ/def2-SVP + PCM(NH3), 240 K, 1 M; target decay >= 103-118; B3LYP probably 10-20 low):**
- amm_SA1_shuttle FINISHED (751290e8, 12-15 23:09): dG_act = 252.35 kJ/mol, 1 imaginary mode (-457 cm^-1), k(240 K, 1 M) = 5.98e-43 s^-1. Far above the NH3 target. Not in the coordinator summary.
- amm_PA1, BN2, PN1 shuttle (and PA1_NH4, cyanamide_NH4): were mid-Hessian at the pause (PA1 final Hessian row 65/75; BN2 TS step 57; PN1 guess Hessian row 8/108). queue.sh was approved at 23:02Z and is running (HANDOFF a897ab2c, 12-15 23:48). This contradicts the coordinator's "launch awaiting approval".
- Earlier GFN2/DFT work (acn/NOTES.md, 3962ab08): NH3+HCN 129; NH3+cyanamide 132; formamidine+HCN 139; formamidine+cyanamide 148; aminoacrylonitrile imine+NH3 151; amidine relay 137 (no autocatalysis); NH4+ relay 176 and cyanoacetylene 169 rejected as artefacts.

**Letters and readout (C3 ws3-readout, M06-2X/def2-TZVP + PCM(NH3) on GFN2 geometries + RRHO; ws3 RESULTS 6580cd48, HANDOFF 638db633; dG for exchange of one NH3 for L, kJ/mol; * CN changed, o ion pair, i imaginary modes; unbound never reported):**

| M | acetate | MeS- | imidazole | HS- | MeNH2 | CN- | Cl- | H2O |
|---|---|---|---|---|---|---|---|---|
| Mg | -47 | 38 oi | -4 | -10 i | -1 | -15 *i | -12 | 13 |
| Al | -101 | -65 i | -6 | -43 | -2 | -43 *i | -55 | 30 i |
| Zn | -46* | -74 i | 3 i | -57 i | -0 i | -35* | -59 i | 44 i |
| Cu | -5* | -52 | -1 i | -37 | -3 | -44* | -38 | 44 i |
| Ca | -63 *i | -39 | 3 | -41 | 0 | -18 *i | -42 | 27 |
| Na | 0* | -13 o | 0 i | 12 o | -3 i | 86* | -45 o | -7 |
| Fe | -48 i | 7 i | - | - | - | - | - | - |

Mutual information 1.46 of 2.58 bits (94 K and 240 K). ddG vs Mg for MeS-: Cu -90, Zn -111, Al -102, Ca -77, Na -51. Processive reader (240 K, 10 mM): Cu/Mg works, 3.1 yr per 100-mer at 240 K, 7.6 d at 270 K, 3.4 h at 300 K; error 2.3e-11 to 3.9e-7 depending on k_link. Al and Zn fail. Ideal window dG -50.3 to -20.7 (right letter), wrong letter >= 18.4 weaker. Release problem: a temperature cycle cannot release a whole-template product (scaling 0.73 for 240 -> 330 K). Caveats: water k_ex only as ranges; ws3 note that "MeS- + H2S pKa 10.3 vs 7" is older than and superseded by ws10.

**Energy currency (C4 ws4-switch, B3LYP-D3BJ/TZVP + PCM, 240 K, 1 M; switch2/RESULTS.md df3f5777, kJ/mol):** IM2 N-sulfonyl imidazole + MeNH2 -50.4; CU1 Cu(II)->Cu(I) thiol->disulfide -38 per Cu (-76.7 per 2 Cu); PP3 phosphoryl imidazolide -29.5; SS1 pyridyl disulfide exchange -26.4 +-10; IM4 -22.0 +-10; PP4 -18.0 +-10; IM1 -76.8 (too strong); CU2 -147.4 (too strong); BN1/BN3/BN4 -15.2 / -5.2 / -10.1 (too weak); PP1 +7.8; PP2 -12.8; IM3 +1.5; SS2 +10.6; SS3 -2.6; BN5 +49.1; BN6 +26.9; SN1 +53.6. The leaving-group deprotonation correction has +-10 uncertainty, mixes M06-2X with B3LYP and ignores ion pairing. TS jobs (IM2, PP3, SS1, C1 in CO2, IM4, PP4, C1 in NH3, IM2 direct) were 60-75% through finite-difference Hessians at the pause.

**Switches.** NH3 acid switch fails: the NH4+(NH3)4 route costs +67 (Cu-SMe), +96 (Zn-SMe), +81 (Mg-OAc) kJ/mol. CO2 carbamate switch (see 2.13): reversible on amines.

**Folding.** NH3-like stand-in: acetonitrile in GFN-FF/ALPB (section 3); no verdict.

**Verdict and confidence.** Best-characterised solvent; thermodynamics (links, letters, currency) are plausible; the decisive barrier data are not in (only sulfamide S-N). Low-medium confidence. Do not rely on cu2fix/Fe rows: unfinished.

**Open questions.** PA1/BN2/PN1 barriers (and whether any beats 103-120); Fe(II) and Cu(II) letter rows; water-poor world (assumption_review_2 A1); ammonium carbamate/ion pairing; release of whole-template product.

**Sources.** main HANDOFF.md, readout_table.txt, acn/NOTES.md (3962ab08); ws3 readout2/RESULTS.md 6580cd48, HANDOFF.md 638db633; ws4 switch2/RESULTS.md df3f5777, HANDOFF.md ecb17a30; ws6 HANDOFF.md a897ab2c, acn/ts/amm_SA1_shuttle.json 751290e8.

### 2.2 Liquid HF (273 K, eps about 84)

**Window (recomputed L = 3760):** decay >= 136.9, ligation <= 87.2, ddG >= 26.4, drive >= 39.2 kJ/mol.

**Backbone survival (ws2 solv2/RESULTS.md b61832b4; B3LYP-D3BJ/def2-TZVP//GFN2 + IEF-PCM, 273 K, 1 M, pure-liquid solvent; kJ/mol, negative = hydrolysis/solvolysis favourable):** aminoborane B-N -34 (+H+: -169); phosphoramidate P-N -49 (-183); phosphazene P=N-P -22 (-164); sulfamide S-N +10 (-125); phosphoramidate P-O-C -35 (-104); amide control +37 (-97); urea control +18 (-117); thiazyl S=N +9. "+H+" columns use pK_BH+ with H0 -15.1; error +-1 pK (+-5.2 kJ/mol); the amine leaving group adds about -145 kJ/mol. Caveat: the protonation calibration failed for H2SO4 (section 1.3), so +H+ numbers are relative only.

**Barriers (B3LYP-D3BJ/def2-SVP + PCM, 273.15 K; threshold G_dec >= 134 / 139 / 144 for L = 1e3 / 1e4 / 1e5; ts2/ts/HF_BN_precx.json f02e901b, 12-15 22:04):**

| TS | dG_act vs separated | pre-complex binding | intrinsic barrier | note |
|---|---|---|---|---|
| HF_PAO_shuttle (P-O-C) | -7.6 | -15.3 | +7.7 | -505 cm^-1; FAILS in HF |
| HF_BN_shuttle (B-N) | -4.0 | -89.6 | +85.7 | soft -64 cm^-1 TS, tentative; fails |
| HF_PA1_shuttle (P-N) | 198 printed | - | - | INVALID: 0 imaginary modes; v2 pending |

This supersedes the coordinator's "pre-complex barrier still needed".

**Letters/readout and switches (C4 ws4, M06-2X + PCM; C10 ws10).** Release by protonation in neat HF (H0 -15.1; via DNA / PhNO2): Cu(I)-MeS- -60/-74; Cu(I)-HS- -128/-143; Cu(I)-imidazole -48/-62; Mg-acetate -76/-91; Mg-imidazole -79/-94 kJ/mol. Conclusion: no letter switches in neat HF; fluoride-buffered HF at H0 about -5 to -7 brings Cu(I)-imidazole and Cu(I)-MeS- to +-20; DNA/PhNO2 spread 15 kJ/mol and constant. ws10: Ca in HF (all FORMAL) imidazole -59.5, AcOH -5.5, MeSH -23.8.

**Verdict.** Ruled out for N-linked and P-O-C backbones (thermodynamic hydrolysis plus barrier too low). Only sulfamide S-N and amide-like links are marginal thermodynamically, with no barrier data. Confidence medium-high for "ruled out" on current link set.

**Open questions.** P-N shuttle v2; whether non-protic-leaving-group links (B-O, Si-O, P-C) survive; fluoride buffering.

**Sources.** ws2 b61832b4 (RESULTS.md, HANDOFF.md), f02e901b; ws4 df3f5777.

### 2.3 H2S (200 K, eps 9.3)

**Window:** decay >= 99.7, ligation <= 63.3, ddG >= 19.3, drive >= 28.7 kJ/mol (recomputed).

**Backbone survival (ws2, same method, 200 K):** aminoborane B-N +47; phosphoramidate P-N +24; phosphazene +45; sulfamide +26; P-O-C +46; amide +59; urea +38; thiazyl S=N 0 kJ/mol. All positive (link stable against H2S solvolysis); the least hostile protic solvent in the screen. Caveat: GFN2/DFT thermodynamics only, no barriers.

**Letters and readout (ws10 analysis_ws10.txt eae23010; M06-2X + PCM; kJ/mol bare/cluster-continuum; F FORMAL, * imaginary mode):** Mg acetate -240.9/-243.3*, imidazole -99.3*, AcOH -56.9*, MeSH -20.3*; Zn acetate -192.6/-194.9*, MeS- -199.9/-175.8*F, imidazole -85.7*, HS- -185.3/-195.1*, AcOH -19.0*, MeSH -11.7*; Cu acetate -83.8/-86.1*, MeS- -129.7/-105.6*F, imidazole -49.5*, HS- +3.7/-6.1*, AcOH +9.4*, MeSH -10.3*; Ca all VOID. DFT re-opt (M06-2X/def2-SVP+PCM geometry, GFN2 RRHO, TZVP+PCM single point; 7 of 7 finished): Mg HS- -162.6/-172.4, MeS- -182.4/-158.3F; the DFT parent is 23.4 kJ/mol below the GFN2 parent. This supersedes the coordinator's "Mg-HS-/MeS- void". Reader-speed rows only for H2S (days to 1e41 yr); water k_ex x10^+-2.

**Switches (ws4).** H2S by imidH+ (relative): +47, -58, +63, +172, +107; free letters relative to imidH+: acetate -45.5, MeS- -65.9, HS- -49.6. The imidH+ buffer gives no switch. Aqueous pKa not used (over-extension item 4).

**Folding stand-in.** CH2Cl2 (section 3). Older basin-hopping (H2S proxy): mixPA_BN_one gap 48.1 kJ/mol, 6/6 distinct, pairD 0.58, 2.8 sites/seq; mixPA_BN_caps gap 101; B-N 5.5 sites/seq. Potential energy only.

**Verdict.** Not ruled out; stable links, strong metal binding (letters may bind too strongly; no switch). Low confidence. ws2 ext.py (trace-water hydrolysis in 8 solvents, IL eps 10/12/15) queued, not finished.

**Sources.** ws2 b61832b4; ws10 bd25a666, eae23010; ws4 df3f5777; main foldscreen/FINDINGS.md 3962ab08.

### 2.4 SO2 (240 K)

**Window:** same as NH3 240 K (76.4 / 120.0 / 23.2 / 34.4, recomputed).

**Backbone survival (ws2):** link table (DFT, 240 K) and SO2 insertion/metathesis kJ/mol: B-N +28; P-N +19; P-O-C +46; S-N +90; phosphazene metathesis -129; thiazyl metathesis -48; N-H insertion +47; B-N Lewis adduct +7; Me3N adduct -51. So SO2 attacks P=N (metathesis) and thiazyl; B-N and P-N insertions are uphill but small.

**Letters (ws10):** SO2 240 K Cu acetate -86.1/+44.0*, imidazole -98.0F, AcOH -36.4*; Mg/Zn/Ca VOID/UNBOUND. DFT re-opt Zn: acetate -216.5/-86.4*, imidazole -121.3*F, AcOH -56.5*. A 130 kJ/mol bare-vs-cluster gap for Cu acetate remains. SO2 Ca/Mg stay untested.

**Folding stand-in.** Acetone (section 3).

**Verdict.** Phosphazene and thiazyl are out; B-N / P-N / sulfamide ambiguous. Low confidence.

**Sources.** ws2 b61832b4; ws10 bd25a666, eae23010; ws8/ws1 folding.

### 2.5 H2SO4 (298 K, eps about 100)

**Window:** decay >= 149.6, ligation <= 95.4, ddG >= 28.8, drive >= 42.8 kJ/mol (recomputed).

**Backbone survival (ws2; kJ/mol at 298 K):** aminoborane +27 (+H+ -102); phosphoramidate P-N +38 (-91); phosphazene -32 (-169); sulfamide +93 (-36); P-O-C +37 (-20); amide control +89 (-40); urea +64 (-65); thiazyl +45. With protonation at H0 -12.0 (error +-5.7 kJ/mol) all amine-leaving-group links hydrolyse (amine leaving group adds about -129). The H2SO4 protonation calibration FAILED (max error 110 kJ/mol; ws2 prot2_calib.json 02dd95f4); SVP re-opt only 2 of 10 species done (prot2_reopt.py). Caveats: Pvap 1e-9 bar (+-6); H2SO4 oxidises and sulfonates; the ws4 acid-switch calibration disagreed by 230 kJ/mol between the two references, so no conclusion.

**Verdict.** Ruled out for the tested links. Sulfamide and amide are the least bad but need a barrier. MIT_solvents.md (3962ab08): H2SO4 stability reviewed (Bains, Petkowski, Seager). Confidence medium.

**Sources.** ws2 b61832b4, 02dd95f4; ws4 df3f5777; main lit/MIT_solvents.md.

### 2.6 Liquid sulfur (S8) and polysulfide melts (C9, ws9-sulfur; T 400 / 500 K)

**Window:** 400 K decay >= 201.7, ligation <= 129.0, ddG >= 38.7, drive >= 57.4; 500 K 253.1 / 162.2 / 48.4 / 71.7 kJ/mol (recomputed).

**Thermodynamics (DFT, B3LYP-D3BJ/def2-TZVP//GFN2 + RRHO + ALPB(CS2) stand-in, 1 M; SUMMARY.md 65ba610b; kJ/mol at 400 / 500 K):**
- PMe3 -> Me3P=S -102.5 / -101.5; P(OMe)3 -106.9 / -103.7; P(NMe2)3 -113.6 / -111.7 (S insertion into P(III) is very favourable).
- B-H -> B-SH -70.3 (H3B.NMe3) and -77.4 / -77.8 (H2B=NMe2).
- 2 Me2NH -> Me2NSNMe2 + H2S +93.7 / +96.2.
- MeSSMe -> MeSSSMe -1.9 / -0.8; -> MeSSSSMe -1.0 / -0.5.
- Me3N -> Me3N+-S- +91.7 / +93.8; Me2S -> Me2S=S +48.8 / +49.5; MeSCN -> MeSSCN +18.2 / +18.8.
- Phosphazene metathesis 2 Me3P=NMe -> 2 Me3P=S + MeN=S=NMe -33.5 / -38.8 (GFN2 +54.6 / +49.3: GFN2 sign is wrong).
- S insertion into P-N link +67.7 / +68.4; N-H of phosphoramidate +101.5 / +107.8.
- Homolysis (compare G_dec floor 202 at 400 K, 253 at 500 K):

| bond | 400 K | 500 K |
|---|---|---|
| MeS-SMe | 222.4 | 213.6 |
| MeSS-SSMe | 81.4 | 69.3 |
| MeSSS-SSSMe | 101.0 | 88.2 |
| S8 ring opening | 122.9 | 119.1 |
| Me2P(S)-SMe | 234.7 | 222.9 |
| Me2B-SMe | 382.7 | 371.2 |

- Ionic amine routes: Me3N + S8 -> zwitterion +114.9 / +125.2; 2 Me2NH + S8 -> [Me2NH2+][Me2N-S8-] +17.4 / +40.1; Me2NH + S8 -> Me2N-S8-H +46.8 / +56.4; 3 Me2NH + S8 ion pair solvated -1.5 / +36.1; 2 MeNH2 + S8 +295 / +315. Ion-pair cluster sampling was poor and needs MD-based redo.
- Early GFN2 (NOTES.md 9fcff812): PMe3 -55.6 (400 K), P(OMe)3 -10.3 (artefact), phosphazene +47/+40. Superseded by DFT.

**Reactive MD (res_md, 3101ea02; 5 ps GFN2 at 400 K):** PMe3, Me3N, Me2NH, MeNH2, H3B.NMe3, aminoborane all show no bonds formed or broken. Contradicts the DFT thermodynamics for P(III): it only means no barrier below about 60-70 kJ/mol; treat P(III) + S8 as likely reactive.

**Solubility (C5 protocol; delta_fit, with +1.5 polar bias, chi at l12 = 0, 400 K; delta_S8 25.6 exp, ring self-check 29.5):**

| 4-mer | delta_fit | delta+1.5 | chi(S8) |
|---|---|---|---|
| phosphoramidate P1 (S8 letters) | 21.4 | 22.9 | 0.30 |
| phosphazene P2 (S8 letters) | 16.4 | 17.9 | 2.56 |
| S0 S8 ring | 28.0 | 29.5 | 0.66 |
| S1 disulfide | 18.5 | 20.0 | 1.35 |
| S2 tetrasulfide | 19.1 | 20.6 | 1.07 |
| S3 thiophosphonate | 17.6 | 19.1 | 1.78 |
| S4 thioborane | 17.9 | 19.4 | 1.65 |
| S5 thiazyl | 17.7 | 19.2 | 1.73 |
| tet_phosphoramidate (a/p/b/s letters) | 24.1 | 25.6 | 0.00 |

S-rich chi 1.07-1.78 means insoluble. Like-for-like P1 passes, P2 fails. The earlier chi about 0 for phosphoramidate used a/p/b/s letters (not like-for-like).

**Queue status (queue5, runner.py, started 15 Dec 22:42; HANDOFF_C9.md b11c8f5e, 12-15 23:03):** GFN2 scans for B1, B3, B4, B5, B6, B7, B9 done by 23:42 (B8 not finished); DFT TS stage (SVP+PCM -> geomeTRIC TS -> TZVP+PCM) pending; results to ts/RESULTS.md (does not exist yet). Lead MD (sol_P1let, 88 atoms in 12 S8, 400/500/450 K, then 9 solutes at 500 K, seeds 11/13, 550 K) pending. Fixes: PySCF overwrote geomeTRIC hessian="file:" -> ts.py passes `hess_data=`; P1 coh ckpt held 110 MB gfnff_topo files -> squashed and gitignored.

**Energy currency / switches.** Not studied in S8. Letters: HSAB (soft metals favour S donors); no readout run.

**Verdict.** Only P1 (phosphoramidate with S8-like letters) passes solubility, but N-H/P-N is sulfurised thermodynamically (+101 and +68 are unfavourable, i.e. good) and P-N S-insertion is +68 (not favourable): the link may survive thermodynamically; homolysis floors for P-S (235) and B-S (383) exceed the 202 floor. Low-medium confidence; barriers decide.

**Sources.** ws9 SUMMARY.md and delta_srich.md 65ba610b; NOTES.md 9fcff812; HANDOFF_C9.md b11c8f5e; res_md 3101ea02.

### 2.7 Chloroaluminate molten salts (NaAlCl4 450 K, NaAl2Cl7 450 K; ws0-melt)

Method: GFN2 MD, 5 ps in 1 ps pieces, spherical logfermi wall, etemp 1000 (melt.py dc3b04a8, 12-15 04:26; melt.log 3dffcd25). NaAlCl4: 7 units; NaAl2Cl7: 5 units. 8 of 8 chloroaluminate jobs finished with no backbone bond broken:

| job | contacts to solute |
|---|---|
| NaAlCl4 phosphazene | N1-Na 2.26 A, P2-Na 2.93 A |
| NaAlCl4 aminoborane | H12-Na67; B1-Na 3.00 A |
| NaAlCl4 phosphoramidate | O4-Na 1.93 A, P3-Na 2.99 A, O2-Na 2.79 A, N9-Cl 2.95 A |
| NaAlCl4 thiazyl_phos | N1-Na 2.35 A, O4-Al 2.55 A, N5-Cl 2.94 A |
| NaAl2Cl7 aminoborane | H12-Na75 only |
| NaAl2Cl7 phosphazene | N1-Na 2.29 A |
| NaAl2Cl7 phosphoramidate | O4-Al29 1.88 A (Lewis-acid attack at P=O), O4-Na68 |
| NaAl2Cl7 thiazyl_phos | O4-Al45 1.82 A, N5-Na 2.73 A |

Window at 450 K (recomputed): decay >= 227.4, ligation <= 145.6 kJ/mol. Caveats: 5 ps only; sees barriers below about 60-70 kJ/mol; no energetics, no solubility, no Lewis-acid-base thermodynamics (AlCl4-/Al2Cl7- will bind basic N/O strongly, and the Al-O contacts at 1.8 A suggest P=O gets complexed). Verdict: survives fast reaction in 5 ps; not otherwise characterised; low confidence.

Sources: ws0-melt melt.log 3dffcd25; res/NaAl2Cl7__phosphoramidate.json 735a5f30.

### 2.8 K2S5 melt (500 K)

Same protocol but GFN1-xTB (`--gfn 1`; GFN2 K2S5 blew up in step 1); 6 units. Results: aminoborane B1-K 2.89 A; phosphazene only C8-K/H-K contacts; phosphoramidate O2-K 2.81 A, O4-K 2.83 A; thiazyl_phos FAILED repeatedly at 2 ps ("piece stopped early (1 frames)"). No backbone bond broken in the three finished jobs. GFN1 is not validated for polysulfide; window at 500 K as for S8 (253.1 / 162.2). Low confidence. Source: ws0-melt 3dffcd25, dc3b04a8.

### 2.9 Liquid N2 (77 K)

**Properties:** delta 11.9, Vm 34.7, rho 0.808 (section 1.2). Window (L = 3760): ligation <= 23.8, decay >= 37.8, ddG >= 7.4, drive >= 11.0.

**Links (C7, ws7-cold, summary_dative.txt 6ac06e05; CP-MP2-corrected B3LYP-D3BJ dative bond energies, PCM electrostatics only):** floors floor_slow 37.8 / floor_fast 17.2 / ceil_perm 43.5 kJ/mol; ddG_min 7.4. Strict IN: OMe2-BF3 41.5, SMe2-AlMe3 43.0, SMe2-GaMe3 43.5, MeCN-GaMe3 38.8, OMe2-GaMe3 39.1. Letter set with fast floor: {BMe3:SMe2 18.8, BF3:OMe2 41.5}, margin 17.0. NMe3/BMe3 exchange is interchange: electronic hump +26 over separated (+34 over encounter complex), upper bound; dG_ex 38.6 at 77 K. Lifetime NMe3-BMe3 (N2): 1.0e18 yr dissociative, 2.2e9 yr at 1 mM free base, 2.2e6 yr at 1 M (summary_lifetimes.txt fbdfc1c2).

**Solubility:** delta window 8.9-14.9 (l12 = 0), 10.0-13.3 (l12 = 0.023). A1-A6 chi 0.94-4.05 (all fail; A5 best 0.94 at lowest l12). Engineered siloxane:SiMe3:L4 chi 0.31 (marginal, margin +0.19). Property constancy worst swap 23 RT, best matched set 2.0 RT (SMD, qualitative).

**Verdict.** Links feasible; solubility works only for engineered low-delta backbones; no folding in N2 (frozen). Low confidence. Sources: ws7 6ac06e05, fbdfc1c2; ws5 b8d65999.

### 2.10 Liquid CH4 (94 K and 111 K)

**Properties:** delta 14.8 (94 K), 13.9 (111 K); Vm 35.9 / 37.9. Window (recomputed): 94 K 29.2 / 46.3 / 9.1 / 13.5; 111 K 34.6 / 54.8 / 10.7 / 15.9 kJ/mol.

**Links (C7):** 94 K floors 46.3 / 21.2 / 53.3, ddG_min 9.1; 111 K 55.1 / 25.4 / 63.5, ddG_min 10.8. Strict IN at 94 K: PMe3-BF3 51.4, py-BMe3 47.5, PEt3-BMe3 50.7, SMe2-BCl3 51.2. At 111 K: quin-BMe3 63.1, PEt3-GaMe3 61.9, NEt3-GaMe3 57.5, PMe3-BEt3 56.8, py-BEt3 55.3. Letter sets: 94 K {BCl3:SMe2, BF3:OMe2} margin 14.8; 111 K {AlMe3:MeCN, BCl3:SMe2} 15.9 (plus two others at 14.9). Exchange: quin/BMe3 dG_ex 60.3 at 111 K (hump >= +40 at 2.8 A); NEt3/GaMe3 6.3 (flat, associative 5-coordinate Ga). Lifetimes: NEt3-GaMe3 7.1e6 yr dissociative but 8.35e-15 yr (about 2.6e-7 s) at 1 mM free base; quin-BMe3 3.2e9 yr -> 3.1e9 yr (1 mM) -> 1.36e8 yr (1 M). Lifetime depends strongly on free-base concentration. Caveats: Al/Ga treated as monomers though AlMe3 dimerises (about 40 kJ/mol per Al); imaginary modes remain for PMe3-AlMe3, PMe3-GaMe3, OMe2-GaMe3, 26lut-AlMe3, py-AlMe3; B3LYP underbinds N-B by about 20 kJ/mol (CP-MP2 corrected, +-8).

**Solubility:** delta window CH4 94 K 13.0-16.0, 111 K 11.5-15.7 (l12 = 0.02). A5 passes (chi 0.41 / 0.42 / 0.404 and 0.415 recomputed); A2 0.62/0.55, A3 0.80/0.69 fail. A4 constancy worst swap 19 RT; best matched set 1.6 RT. Engineered siloxane L4 0.85 (94 K) and 0.51 (111 K): fail.

**Verdict.** The most coherent cold-solvent candidate: A5 n-butylphosphazene backbone is soluble, dative links are in window at 94 and 111 K. But A5 links (P=N, not dative) have no barrier data and the 77-111 K folding/mobility is unknown. Low-medium confidence. Sources: ws7, ws5.

### 2.11 Liquid C2H6 (94 K and 184 K)

**Properties:** delta 19.1 (94 K), 15.5 (184 K). Window 184 K (recomputed): ligation <= 58.2, decay >= 91.6, ddG >= 17.8, drive >= 26.4.

**Links (C7):** 184 K floors 91.6 / 42.5 / 105.3, ddG_min 17.8. Strictly none in window ("in*" fast-floor only; quin-BF3 104.4 IN; NMe3-BF3 91.0 just below the floor). BH3 adducts are permanent (89-153) below 184 K. NEt3-BMe3 is 25 weaker than NMe3; 2,6-lutidine-BMe3 gives no adduct (-22.5 at 77 K). Letter sets: {BH3:SMe2 82.4, AlMe3:MeCN 46.5} margin 18.3 (min 17.8); {BF3:THF, BH3:SMe2} 20.6.

**Solubility:** 94 K no backbone passes (l12 <= 0.01 needed; benzene l12 0.037, CO2 0.172 measured). 184 K: A2 0.39, A3 0.47, A5 0.34 pass; others 0.53-0.57. A4 constancy 12 RT worst, best set 1.1 RT.

**Verdict.** Warmer C2H6 is a better solvent for backbones but its link window is the weakest. Low confidence. Sources: ws7, ws5.

### 2.12 Titan mixtures (CH4/C2H6, 94 K)

Delta 14.6 (CH4-rich), 16.6 (mixed), 18.2 (C2H6-rich); Vm 37.4 / 40.9 / 44.5 cm3/mol. Window follows 94 K. A5 passes in CH4-rich; C2H6-rich fails (section 2.11). Solid CO2 solubility l12 0.156-0.172 means CO2 as a co-solvent is poor. No dedicated link or readout runs beyond C7. Source: ws5 tables_eng.md b8d65999.

### 2.13 Liquid CO2 (220-280 K)

**Properties:** delta 18.8 / 15.9 / 11.7 (220 / 250 / 280 K). Windows (recomputed): 220 K 69.9 / 109.8; 250 K 79.6 / 125.1; 280 K 89.5 / 140.4.

**Links (ws2):** CO2 insertions/metatheses (kJ/mol, 240 K): B-N +24; P-N +15; P-O-C +52; phosphazene aza-Wittig -72; thiazyl metathesis -2. Carbamic N-H: B-N +60, P-N +36, S-N +47, amide +61, urea +28, MeNH2 +2. Caveat: neutral rows underestimate ammonium carbamate salt formation, which precipitates in liquid CO2.

**Carbamate switch (ws4, eps 1.6, 240 K; CO2 / NH3, kJ/mol):** C1 MeNH2 -> carbamic acid -3.6 / -3.5; C2 2 MeNH2 -> ammonium carbamate ion pair -29.5 / -18.0; C3 Me2NH -2.4 / -1.6; C4 imidazole N-carboxylation +50.7 / +61.4; C5 phosphoramidate N +27.5 / +33.1; C6 sulfamide N +41.8 / +50.8; C7 MeSH S +47.8 / +50.4. A reversible CO2 switch exists on amines.

**Solubility:** A1-A6 chi 1.57-1.88 at 250 K (all fail; l12 = 0.16 from CO2(s) in alkanes); delta windows empty at l12 = 0.16; constancy worst swap 8 RT. Verdict: poor for these backbones; may serve as reagent/switch. ws5 rx reactive MD: only checkpoints for CO2, no results.

### 2.14 Water (minor role)

Allowed only in small amounts. Roles in the files: trace-water hydrolysis of every link (ws2 ext.py, 8 solvents, queued, not finished); water as a ligand (NH3 table: H2O exchange +13 to +44 kJ/mol, so water does not displace NH3 at metals); water k_ex only as Arrhenius-scaled ranges (x10^+-2). assumption_review_2 A1: an NH3 sea on ice dissolves 3-8 mol ice per mol NH3, so a water-poor world is needed. H2O is also one of the seven protic solvents in the link-survival screen (below).

### 2.15 Other solvents

**The 7-solvent protic link-survival screen (ws2, 1 M, B3LYP-D3BJ/TZVP//GFN2 + IEF-PCM):** H2O, NH3, HF, H2S, MeOH, HCN, N2H4 were listed in the task; the results file I read carries columns for H2SO4, HF, H2S, HCN, HCONH2, N2H4 (kJ/mol; T: H2SO4 298, HF 273, H2S 200, HCN 280, formamide 298, N2H4 298, SO2 240, CO2 240 K). H2O and MeOH columns were not found in the RESULTS table I read; flagged as not verified. Full table:

| link | H2SO4 | H2SO4+H+ | HF | HF+H+ | H2S | HCN | HCONH2 | N2H4 |
|---|---|---|---|---|---|---|---|---|
| aminoborane B-N | 27 | -102 | -34 | -169 | 47 | 50 | 27 | -8 |
| phosphoramidate P-N | 38 | -91 | -49 | -183 | 24 | 39 | 38 | 6 |
| phosphazene P=N-P | -32 | -169 | -22 | -164 | 45 | 47 | 72 | 32 |
| sulfamide S-N | 93 | -36 | 10 | -125 | 26 | 46 | 47 | -9 |
| phosphoramidate P-O-C | 37 | -20 | -35 | -104 | 46 | 49 | 47 | 20 |
| amide control | 89 | -40 | 37 | -97 | 59 | 70 | 50 | -9 |
| urea control | 64 | -65 | 18 | -117 | 38 | 26 | 28 | -11 |
| thiazyl S=N | 45 | - | 9 | - | 0 | 57 | 79 | 31 |

Caveats: amines catalyse HCN oligomerisation; hydrazine attacks B-N, sulfamide and amide (negative entries); formamide ranks 3 in solvent_rerank_2.md (3962ab08).

**Rankings (screen/solvent_rerank_2.md, 3962ab08):** warm pressurised NH3 280-330 K first; formamide 3; chloride/polysulfide fluxes as gene medium; CO2 6; SO2 9; H2SO4 11; Titan 12; H2S/sulfur 13; HF 14. Older `inorganic_and_unusual.md` carries a superseded notice. Nitrate melts (LiKNO3): only the 8-mer MD (unstable aminoborane) and flagged as likely reactive with B-H and P-CH3 (ws5 notes); no energetics. ammonia_experiments.md: Griffin 2015 ester ammonolysis, no micelles for ionic surfactants, perfluoroalkyl amide micelles, CALB works in NH3.

**Folding stand-in solvents:** CH2Cl2 (H2S), acetone (SO2), MeCN (NH3-like), hexane (cryo/CO2); ALPB 298 K parameters (over-extension item 5).

---

## 3. Folding screen

**Older foldscreen (main, foldscreen/FINDINGS.md 3962ab08):** basin hopping, GFN-FF + ALPB, 18 backbones, stage A in acetonitrile. No reproducible sequence signal: replicate Jaccard about 0.46 vs unrelated 0.42 at NBH = 60; at NBH = 150 0.54 vs 0.57; L = 8: same 0.43, different 0.45; L = 12: 0.48 vs 0.40; L = 20: 0.35 vs 0.34. CS2/ALPB was unphysical and dropped. H2S/SO2 stand-in numbers in section 2.3.

**Current pipeline (ws1-fold fold2 75f07d0f, 12-15 23:12; ws8-fold-b 83aa68af and HANDOFF_C8 be188e7b):** `pipe2.py`: GFN-FF/ALPB metadynamics at 300 K, dt 1.0 fs, H mass 4, 50 ps pieces (25 ps in control); kpush = f * 1e-3 * Nat Eh, f in {3, 1.5, 0.75}, alpha in {1.3, 0.78}; up to 120 snapshot optimisations per piece; CREGEN 10 kcal/mol window; top-20 RRHO at 240 K; 450 ps per L = 12 run; 4 random "apbs" sequences x 2 replicates. Signal = same-sequence minus different-sequence ensemble similarity (weighted Jaccard, 240 K Boltzmann); CLEAR+ > 0.15, CLEAR- < 0.05; needs 4 sequences x 2 replicates. Rule: a run failing after >= 60% of time is finalised short; otherwise one retry, then missing. Weightings: E, G (E + RRHO 240 K), U (unweighted).

**Results (recomputed with `analyze.py 240 res2`, merged ws1 + ws8, 59 result files; signal E / G / U):**

| family | solvent | nseq | nrun | E | G | U | verdict |
|---|---|---|---|---|---|---|---|
| aminoborane | acetone | 4 | 8 | -0.04 | -0.02 | +0.03 | CLEAR- |
| aminoborane | acetonitrile | 4 | 8 | -0.04 | +0.01 | +0.03 | CLEAR- |
| aminoborane | ch2cl2 | 4 | 7 | -0.02 | -0.01 | +0.06 | no verdict (4th sequence missing) |
| aminoborane | hexane | 3 | 6 | -0.01 | +0.02 | +0.03 | no verdict |
| mixPA_BN_one | acetone | 4 | 8 | +0.08 | +0.04 | +0.01 | ambiguous under E, CLEAR- under G/U |
| mixPA_BN_one | acetonitrile | 4 | 8 | +0.03 | +0.02 | -0.04 | CLEAR- |
| mixPA_BN_one | ch2cl2 | 3 | 6 | -0.10 | +0.05 | +0.04 | no verdict |
| mixPA_BN_one | hexane | 4 | 8 | -0.09 | -0.09 | +0.02 | CLEAR- (newly computed by me, not in the files) |

Thiazyl_phos, phosphoramidate and peptide control were not started. The aminoborane ch2cl2 4th sequence apsbbbpbbspa_r0 is missing.

**Positive control failure (mPE 12-mer, 2-methoxyethyl esters, 302 atoms, acetonitrile, 4 replicates, pipe2 settings, GAS_FALLBACK = True):** all replicates died at 75-225 ps (r0 175, r1 50, r2 100, r3 225 ps) as atoms detached ("no bond partners for atom 89") and the topology broke; ALPB optimisations initially failed to converge ("internal rational function error"), fixed with a gas-phase pre-opt fallback. i/i+6 contacts in the lowest-E conformer: 2, 1, 2, 1 (full helix = 6); replicate similarity 0.00-0.08 (r0-r3 0.53). So every L = 12 CLEAR- means "not detectable with this sampler", not "does not fold".

**Fix attempts:** ws1 plan (fix kpush scaling, all-atom integrity check, rerun ctrl.py) is superseded by ws8's diag8 (16 Dec 01:55, be188e7b): four variants on the same mPE start (baseline, kpush capped at 100 atoms, dt 0.5 fs, no bias) gave topology breaks 1 / 1 / 2 / 0 in 275 ps. Breaks are random (about 1 per 100-300 ps of biased MD); capping kpush and smaller dt did not stop them. ws8 kept the original kpush and added `pipe2.FRAME_CHECK` (default False): cut an MD piece 1 ps before the first frame failing topo_ok, continue with fresh velocities, and drop optimised minima failing topo_ok. Running: q8.sh -> ctrl8.py (control, 4 replicates, about 6 h estimated), then `C8_FIX=1 run_c8.py` L = 12 re-screen into res3/ and ck3/ (about 35 h). L = 20 only if the control folds (length x0.3 decided in len_L20.txt). Potential-energy-only caveat applies to all stand-in solvents.

---

## 4. Container status and resume steps (as of the latest commit on each branch, read 16 Dec)

| container / branch | status | resume |
|---|---|---|
| C0 main | HEAD f316feb5; HANDOFF_C0.md aa0acd6b | `git fetch origin '+refs/heads/*:refs/remotes/origin/*'` and read branch HANDOFFs; main lacks most later results |
| C1 ws1-fold | HANDOFF 75f07d0f; paused to weekly reset (note about 00:00 16 Dec); keeper task trig_01XLh8PVckgthfLJDFpkiZhf disabled | superseded by ws8 FRAME_CHECK approach |
| C2 ws2-solvents (HEAD 28871f56) | HF precx done; PA1 v2 and H2SO4 SVP re-opt (2/10) pending; ext.py pending; keeper trig_01Ggdtw87hSyPmE2RV9XMNGM disabled | `git pull --no-rebase origin main`; `cp -a ckpt/ts2_work_tsopt/. ts2/work_tsopt/`; `cp -a ckpt/work_prot2_svp/. work/prot2_svp/`; env `WS2_SOLV=HF`, `PYSCF_MAX_MEMORY=3000`; at most 3 DFT processes; queue.sh lanes calibration opt -> dft -> report, precx P-N scan -> HF_PA1_v2, ext.py |
| C3 ws3-readout (HEAD 4b2d6e55) | NH3 jobs unfinished: Cu(II) letters (cu2fix), Fe rows, carrier letters; analysis.json sections empty at 03:00 16 Dec | `touch /tmp/ws3_no_readout2; rm -f ~/WAKE; setsid nohup bash nova/readout2/super_ws3.sh &` |
| C4 ws4-switch | queue.sh runs 8 TS jobs (IM2, PP3, SS1, C1 in CO2, IM4, PP4, C1 in NH3, IM2 direct) with tsopt/tsrun.py and hesshelp.py; barrier.py has 3 extensions (thiol nucleophile, S-S 2.05, kind "co2"); IM2/PP3 Hessian 60-75% done; keeper trig_01EnWsTQa7922bWWFbceiPPY remains, fires every 3 h | HANDOFF ecb17a30 |
| C5 ws5-cryo (HEAD 4bc3548c) | tables.md and tables_eng.md b8d65999 (12-16 01:50), HANDOFF 3e501cbe; only 3 engineered designs finished; l12 dimer table empty | continue engineered designs and l12 calibration |
| C6 ws6-barriers (HEAD 940019f9) | SA1 done; PA1/BN2/PN1 shuttle and NH4 extensions running; second restart about 23:37Z | HANDOFF a897ab2c |
| C7 ws7-cold | restarted 16 Dec 00:50 (jobqueue.py rename fix: queue.py had shadowed stdlib `queue`); 70-job queue (Al2Me6 dimerisation; monomers THF, THT, OEt2, SEt2, dmap, BCl3, AlEt3, GaEt3; 25 new adducts each with CP-MP2 correction; 11 identity-exchange scans) | read queue_state.json and summary_*.txt (HANDOFF 6ac06e05); dative.py 1 atm -> 1 M sign bug fixed (+RT ln(0.0831 T) on dG_diss) |
| C8 ws8-fold-b | ctrl8.py control and run_c8.py running per section 3 | HANDOFF_C8 be188e7b |
| C9 ws9-sulfur (HEAD 3bd9d84a) | queue5 per section 2.6 | HANDOFF_C9 b11c8f5e |
| C10 ws10-readout-b | all 7/7 DFT re-opts done; other 69 jobs finished 08:45; VOID rule added to analyze2.py | step 2: update RESULTS.md section 2b with section 2c numbers and send the coordinator a message of 5 lines or fewer (HANDOFF eae23010) |
| ws0-melt | melt screen finished (11/12) | section 2.7-2.8 |

Weekly token budget nearly exhausted; resets Sun 20 Dec 12:00 UTC (coordinator report, unverified). Container map as of 15 Dec 23:15 UTC is in the original task text, not in the repo.

---

## 5. Prioritised open questions and next steps

1. C6: finish PA1, BN2, PN1 shuttle barriers and the NH4 extensions in NH3; compare with the 103-120 kJ/mol decay floor (SA1 252 already passes). Also add B3LYP correction 10-20 kJ/mol.
2. C9: finish the DFT TS stage in S8 (B1, B3-B9), lead MD with P1 letters, redo ionic-amine ion pair sampling with MD; decide if P(III) letters can coexist with S8.
3. C2: resolve P-N HF shuttle (invalid 198 kJ/mol), finish H2SO4 SVP re-opt (8 of 10 species left) and rerun the protonation calibration; run ext.py (trace-water hydrolysis).
4. C8: ctrl8 with FRAME_CHECK; if the control still fails, no folding verdict can be trusted; then L = 12 re-screen and L = 20.
5. C7: finish the 70-job queue (Al2Me6 dimerisation changes AlMe3 letters), settle the C2H6 184 K strict-window gap, check residual imaginary modes.
6. C5: more engineered backbones with measured or calibrated l12 (dimers); pin kij/l12 for CO2-CH4/C2H6 and N2.
7. C3/C10: Fe(II) and Cu(II) geometries, carrier letters, SO2 Ca/Mg and H2S Ca VOID cases, 130 kJ/mol bare-vs-cluster gap for SO2 acetate on Cu.
8. C4: IM2/PP3/SS1 barriers for energy currency in NH3 and CO2.
9. Release of whole-template product (temperature cycle fails; scaling 0.73) and water-poor NH3 world (assumption_review_2 A1).
10. Main hygiene: merge branch results (RESULTS.md on main is stale: older E_coh fit, 3-polymer rms 1.4); the K2S5 melt used GFN1 for all three jobs (one failed).
