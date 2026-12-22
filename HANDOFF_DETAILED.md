# Nova: detailed per-solvent handoff

Written 16 Dec 2026 (UTC) from the files on all 14 branches of origin (fetched 16 Dec). Main HEAD at the time of writing: f316feb5 (15 Dec 16:29). Main has NOT been updated with most later branch results, so many sources below live only on side branches.

Conventions used throughout:
- Markers: ⚠️ INVALID (wrong or failed calculation), ⚠️ UNRELIABLE (method or input known to be weak), ⚠️ SUPERSEDED (replaced by a better calculation), each with a reason; all collected in section 9. Code names (A1-A6, PA1, BN2, PN1, SA1, IM2, PP3, SS1, mixPA_BN_one ...) are defined in the section 8 registry. "(transcript only, not in repo files)" marks results seen only in the working conversation.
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
| NH3 (240 K) | phosphoramidate / sulfamide / B-N links; Cu/Mg processive metal-ion reader; sulfonyl- or phosphoryl-imidazole currency | thermodynamics ok; link barriers (C6) partly done: sulfamide S-N 252 and phosphoramidate P-N 200 kJ/mol, one path each and not proven lowest; others running |
| cold liquids (N2 77, CH4 94/111, C2H6 94/184 K) | dative B-N / Al,Ga-N,O,S,P links (HSAB letters); apolar backbones | links in window only for N2 and CH4; C2H6 184 K has no strict hit; solubility of known backbones fails except A5 phosphazene in CH4 and A2/A3/A5 in warm C2H6 |
| liquid sulfur (400-500 K) | phosphoramidate P1 (S8 letters) passes solubility (chi 0.30); P(III) and amines react with S8 thermodynamically | TS barriers pending |
| chloroaluminate / K2S5 melts | no backbone bond broke in 5 ps GFN2 MD, but Lewis-acid attack on P=O at NaAl2Cl7 | screen only |
| HF, H2SO4 | protic solvents destroy all N-linked backbones thermodynamically; HF P-O-C and B-N barriers too low | essentially ruled out for these links |
| H2S, SO2 | link thermodynamics less hostile in H2S; SO2 inserts into links | not fully ruled out; weak data |
| CO2 | carbamic acid chemistry reversible on amines; solubility fails for A1-A6 | poor |

Ruled out (with caveats): HF and H2SO4 for amine-based links (acid hydrolysis, section 2.2 and 2.5); aqueous pKa-based switches (dropped by over-extension review); Al and Zn as processive readers; neat-HF letter switches; ethane 94 K for all tested backbones.

Top open questions (details in section 5): (1) C6 link barriers in NH3 for PA1/BN2/PN1; (2) C9 TS barriers in S8; (3) folding: no sampler yet reproduces a positive control; (4) engineered low-delta backbones in cold liquids; (5) measured l12 pairs; (6) the water-poor world problem for NH3 on ice; (7) Fe/Cu(II) readout geometry.

**Second-pass updates (16 Dec).** (1) The H2O and MeOH solvolysis columns exist (solvolysis.json) and complete the 7-solvent table (section 2.15): H2S and HCN are the most benign protic media, water, MeOH, HF and hydrazine hostile to B-N/P-N/P-O-P/P=N. (2) Non-H-bond recognition gives only binary or weak codes (section 6.1). (3) Polytype copying is robust but the phenotype is nearly mute; flexible reader results are invalid (6.4). (4) The acid switch fails in NH3 (+67 to +96 kJ/mol); the early +11/+25 estimates were PCM artefacts (2.1). (5) Amidine autocatalysis fails (137 vs 129 kJ/mol) and cold NH3 half-lives are 5e7 yr at 129 kJ/mol, so warm pressurised NH3 or a catalyst is needed. (6) No worked non-aqueous genetic polymer exists in the literature (section 7). (7) All folding verdicts are invalid (section 9).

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

### 1.1a What barrier calculations can and cannot establish (added 22 Dec, C6)

**The statement, in C6's wording:** *"Barrier calculations can fail a link, but not prove it safe. A pass means only that no failing route was found among those tested."* Decay takes the easiest route, so a computed path bounds the true barrier from above. This is a limit on the whole ammonia and HF barrier approach, not a caveat on any one number: the track has been framed as asking which links clear the decay floor, and strictly it can only answer which ones fail it.

Three qualifications, all C6's:
1. **The ceiling holds only within method error, and only for a TS shown to connect to the reactants** (an IRC, and the lowest reactant conformer). Neither has been done for any barrier in this project. B3LYP tends to read 10-20 kJ/mol low here, so a computed 95 against a floor of 103 does not clearly fail a link either. **The method error cuts both ways: barriers near the floor settle nothing in either direction.**
2. **There is one genuine floor:** a barrier cannot be below its own reaction dG. For PN1 that is about 59 kJ/mol at 1 M (being cross-checked), far short of the 103 needed, so it does not settle PN1.
3. **A pass is still evidence if the plausible routes are covered systematically** — NH3 relay, NH4+, the link's own H, and dissociative. That is a defined, finite set, so "we tested the four routes that matter" is a much stronger claim than "we tested one".

**The best independent check available (C6's suggestion, NOT yet done): measured ammonolysis rates for compounds of the same classes** (phosphoramidate, sulfamide, phosphazene, aminoborane). A measured rate includes every decay route at once, so it bounds the real barrier without needing an exhaustive path search. This is the one line of evidence that could show a link IS safe, and it is a literature search rather than compute. **Recommended as the highest-value next step for the ammonia track.**

### 1.1b Reversibility screen (added 22 Dec, then LARGELY RETRACTED the same day)

⚠️ **The strong form of this screen is WRONG. It is kept here as a recorded error, because it was acted on.** C6 refuted it (review in HANDOFF.md on ws6-barriers); the retraction was sent to C2 and C6 on 22 Dec.

**What was claimed.** That microscopic reversibility links the two copy-cycle windows, so dG(solvolysis) >= G_dec_min - G_lig_max for any link, and that this ruled out BN0/BN1 in NH3 and ten link types in HF.

**Why it is wrong.**
1. **The two windows are not two barriers on one path.** G_lig_max is a ceiling for CATALYSED ligation (a replicase analogue at the growing end); G_dec_min is a floor for UNCATALYSED background solvolysis. Microscopic reversibility holds per reaction path, so the two cannot be subtracted. A cell that catalyses ligation is not bound by the gap. This is exactly what a polymerase does.
2. **The DNA test refuted it and was misread as confirming it.** The screen demands about 76 kJ/mol of activation for DNA in water and biology supplies about 64. That is the screen rejecting the one example known to work. It was written up as "within 12 kJ/mol, predicts both steps", which was motivated reasoning.
3. **Sign error on BN0/BN1.** linkchem.py writes BN0 (amine exchange onto H3N-BH3) and BN1 (dehydrocoupling) as FORMATION reactions, while BN2/PN1/PA1/SA1 are ammonolysis. Negative BN0/BN1 means they form downhill, which is favourable. The "RULED OUT" verdicts on them were a sign flip, from reading the section 2 summary table instead of linkchem.py.
4. **BN2 is not made by the reverse of its decay.** Its link is formed by dehydrocoupling with loss of H2 (BN1), so reversibility never connected its ligation to its ammonolysis.

**What survives.**
- **Narrow form, still valid:** for UNCATALYSED, UNACTIVATED direct condensation, where ligation really is the reverse of solvolysis, dG(solvolysis) >= G_dec_min - G_lig_max. On that basis PA1 and SA1 fail in NH3 and PN1 passes — but note PN1's dG was corrected on 22 Dec from +51.6 to a range of about +41 to +61, which straddles the 43.6 gap instead of clearing it, so even the narrow form no longer gives PN1 a clean pass. Most cell architectures of interest catalyse ligation, so this case is narrow.
- **Catalysis-independent equilibrium floor (C6):** the polymer must be favoured over free monomer at the working concentration, dG(solvolysis) > RT ln(1/cM) = 9.2 kJ/mol at NH3 240 K, cM = 10 mM. By solvent/T (kJ/mol): N2 77 2.9 | CH4/C2H6 94 3.6 | CH4 111 4.2 | C2H6 184 7.0 | H2S 200 7.7 | CO2 250 9.6 | NH3/SO2 240 9.2 | HF 273 10.5 | H2SO4 298 11.4 | S8 400 15.3 | NaAlCl4 450 17.2 | S8 500 19.1. PA1 (+5.0) and SA1 (+6.1) miss the NH3 floor by 3-4, which is inside DFT error; BN2 (+8.1) is marginal. ⚠️ This is an EQUILIBRIUM statement and is NOT a rule-out either: DNA's phosphodiester is downhill to hydrolysis in water and survives behind a barrier (half-life of order 1e7 yr). A driven, kinetically trapped system can hold a thermodynamically doomed link.

**One refinement worth keeping (C2).** The drive available from an activated monomer is not fixed: the shortfall assumed the leaving group at 1 M, and at concentration x it falls by RT ln(1/x). So a condensation's reach is set by how well the leaving group is removed, which is how biology does it (pyrophosphatase pulling PPi off the dNTP step). For the HF links with IM2 this would need the leaving group below about 6e-4 (P-O-C), 4e-7 (B-N) and 1e-6 M (P-N). A requirement on the system, not an absolute rule-out.

**The standing conclusion.** There is no cheap thermodynamic rule-out for links in a catalysed cell. The binding constraint is kinetic: the decay barrier must exceed G_dec_min. That is what C2 and C6 were already computing, and the barrier work was correctly prioritised before this detour.

### 1.2 Solubility model

Flory-Huggins: chi = Vs [(d1 - d2)^2 + 2 l12 d1 d2] / RT; long chains need chi < 0.5. Critical chi_c = 0.5 (1 + 1/sqrt(r))^2: 1.244 (r = 3), 1.125 (r = 4), 0.749 (r = 20).

Hildebrand delta from cohesive energy (ws5-cryo, `tables.md`, b8d65999, 12-16 01:50):
- GFN-FF 16-molecule clusters; calibration E_coh = 0.940 E_int + 5.65 (rms 6.2 kJ/mol over 14 liquids) vs proportional E_coh = 1.082 E_int (rms 6.6). Vm = 1.784 V_vdW (rms 4.6 cm3/mol).
⚠️ SUPERSEDED: - Older fit on main (small liquids, E_coh 25-51 kJ/mol): 0.362 E_int + 23.5, applied 3-6x outside its range. The ws5 fit is newer and validated on polymers; main RESULTS.md (f316feb5) still quotes the older fit and "rms 1.4" for 3 polymers.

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

❗ **WITHDRAWN 22 Dec (C5): the engineered-design chi and delta values here, including siloxane:SiMe3:L4 (chi N2 0.31, delta 11.4), are wrong; see section 9.2.** Engineered backbones (tables_eng.md, only 3 designs finished): reference validation rms 1.77 over 6 refs (C6F14 11.7 vs 12.1; TMS 15.2 vs 12.4; neopentane 13.8 vs 12.9; PIB 14.1 vs 16.0; PFPE 12.1 vs 12.5; fluorosilicone 22.1 vs 19.6); class corrections fluoro -0.56, silyl -2.77. Best so far siloxane:SiMe3:L4, delta 11.4, 29 vol% letter: chi N2 0.31 (marginal), CH4 94 K 0.85 (fail), CH4 111 K 0.51 (fail, margin -0.01), C2H6 94 K 4.07, C2H6 184 K 0.86, CO2 280 K 0.12. The l12 dimer table is empty (default 0.02 used).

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
| ⚠️ INVALID: protonation calibration, H2SO4 (M06-2X, implicit) | water->acetone calc -26.6 vs exp +31.2; water->NMA -117.9 vs -7.5; water->DMU -117.2 vs -10.5; acetone->NMA -91.3 vs -38.7; acetone->DMU -90.6 vs -41.7; NMA->DMU +0.7 vs -3.0. Max error 110 kJ/mol. FAILS the 15 kJ/mol criterion | ws2 prot2_calib.json 02dd95f4 |
| ⚠️ INVALID: acid-switch calibration (ws4, cluster-continuum) | HF residuals +19, +5, +37, -61; H2SO4 +105, -125, -102, +123; H2S -2, +21, -19 kJ/mol. All fail; only relative schemes used | ws4 switch2/RESULTS.md df3f5777 |
| ⚠️ UNRELIABLE: P=S bond (GFN2) | underbinds by about 45 kJ/mol per bond vs DFT | ws9 SUMMARY.md 65ba610b |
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

**Backbone survival / link thermodynamics** (main HANDOFF, 3962ab08; B3LYP-D3BJ/TZVP + PCM(NH3), 240 K; kJ/mol at 1 M / neat NH3): BN2 +15.2 / +8.1; ⚠️ **PN1 (P=N-P): +58.7 / +51.6 is WITHDRAWN (22 Dec, C6 cross-check). linkchem.py missed a more stable product tautomer, HN=PMe2-NHMe, 10.9 kJ/mol lower. Corrected ammonolysis dG in neat NH3 at 240 K: +40.7 (the original 2-P chain) and +61.4 (the inner link of a 3-P chain). Quote about +41 to +61**, since the two models differ by 21 kJ/mol and each species has one conformer. PN1 still resists NH3 at equilibrium, but this says nothing about the barrier; PA1 (phosphoramidate P-N) +12.1 / +5.0; PA2 +38.1 / +31.0; SA1 (sulfamide) +13.2 / +6.1; BN0 -14.1 / -21; BN1 -15.2.

**Barriers (C6, ws6-barriers; `nova/acn/ts_opt.py`; B3LYP-D3BJ/def2-SVP + PCM(NH3), 240 K, 1 M; target decay >= 103-118; B3LYP probably 10-20 low):**
- amm_SA1_shuttle FINISHED (751290e8, 12-15 23:09): dG_act = 252.35 kJ/mol, 1 imaginary mode (-457 cm^-1), k(240 K, 1 M) = 5.98e-43 s^-1. ✅ GEOMETRY VERIFIED (22 Dec, conncheck + all-atom): right molecule, right S-N cleavage. ⚠️ But the H reaches the leaving N from the sulfamide's OWN N-H, not the relay, so this is **an alternative path and an upper bound, NOT the relay barrier**. Do not quote it as the sulfamide link's decay barrier.
- **22 Dec update (ws6 df28520):** amm_PA1_shuttle converged at dG_act = 200 kJ/mol. ✅ GEOMETRY VERIFIED (22 Dec, conncheck + all-atom: its only flagged contact is the forming N-P bond). ✅ **It is ONE FULL STEP, not a first step (22 Dec): with C4's downhill check added, PA1 connects reactants to products.** The earlier worry came from P-N still being 1.87 A at the TS. SA1 (252) passes the same check. Both remain upper bounds (section 1.1a). ⚠️ INVALID GEOMETRY, STOPPED (22 Dec): amm_BN2_shuttle (the attacking N sat 3.9 A from B and the complex came apart) and amm_PN1_shuttle (embed() placed the NH3 on top of a methyl and the P-N chain rearranged before the scan began). Neither had a number in this doc. Both wait on the soft_scan fix; PN1 goes first. ⚠️ INVALID: NH3+cyanamide_NH4 (6 kJ/mol) never converged; withdrawn and requeued.
- ✅ **NEW CODE GUARD (C6, 22 Dec): ts_opt.py now REJECTS a starting guess unless following its lowest mode downhill in xTB leads back to the reactants on one side.** It accepts 6 existing good guesses and rejects the PN1_NH4 one. This catches C6's two proton-shift jobs, and it is now a check that fails loudly rather than a paragraph in NOTES.md - the lesson recorded after the NH4+ template error recurred, applied properly this time. ⚠️ **Correction (C6): this guard would NOT have caught the coordinator's bent attack**, which the coordinator had claimed it would without checking. A wrong-side path still joins reactants to products, and C6's own 74-degree guess passed this very test. **So there is a SECOND, separate guard, also pushed: ts_opt.py refuses "subst:" at a saturated carbon, and rejects any "sn2:" guess whose attack angle is under 155 degrees.** Tested against the coordinator's template and against a 74-degree geometry: both refused. It takes two independent guards to close the two error classes, not one. In the latest ws6-barriers push. The three sn2C anion runs do NOT need a restart: C6 ran the same test on their guesses earlier and both sides led to reactants and product.
- ⚠️ **PA1_NH4 IS ALSO NOT A BARRIER (C6, 22 Dec).** The same test shows both sides of its mode lead to the SAME intermediate, with NH3 already on P, so the run is a proton shift partway along the route rather than the rate-limiting step. When it converges its energy will be reported as one point on PA1's acid route, not as the barrier. ✅ **Labelling now enforced in code (C6): anything that is not a valid barrier is saved as NOT_A_BARRIER with the field "dG_of_this_point_kJ", and the file carries NO dG_act and NO rate**, so such a number cannot be read as a barrier from the table alone. C6 will restart PA1_NH4 once it converges so it receives that label. **So BOTH acid routes are untested: PA1 in acid and PN1 in acid are open.** PN1's is rebuilt and queued as amm_PN1Hplus_shuttle (chain protonated where the proton is most stable, NH3 attacks P, a second NH3 passes the proton on), after amm_PA_SN2. PN1_shuttle at step 19, close to converging.
- ⚠️ **PN1_NH4 STOPPED, NO RESULT; the acid-route number below is WITHDRAWN (C6, 22 Dec).** The search followed the proton hopping between two N atoms rather than the link breaking, then slid back towards the reactants. C6's guess check tested geometry only, not what the starting mode actually moves - the same class of miss as the coordinator's bent-attack error, and the reason C6 asked for the mode to be checked on the anion jobs. **PN1 in acid is UNTESTED: do not quote the ~9 kcal/mol scan maximum below.** C6 is building a guess on the likelier mechanism: the chain takes the proton first (downhill in rough xTB), then NH3 attacks P with a SECOND NH3 as base. Until it runs, "PN1 works without activation" stays unquotable. PN1_shuttle (step 17, converging) will report alone.
- ⚠️⚠️ **EARLY WARNING: PN1 may be acid-labile (C6, 22 Dec, LOW confidence, xTB scan only).** The xTB scan maximum for PN1_NH4 is about 9 kcal/mol against 88 for the NH3-relay path. If that survives DFT, **the acid route puts PN1 far below the 103-120 decay floor and removes the one link that passed every screen unactivated.** PN1's verdict needs PN1_NH4 as well as PN1_shuttle, so the "PN1 works without activation" line in section 1.1b must not be quoted until both are in.
- ⚠️ **MAIN STILL HAS THE BROKEN soft_scan as of 22 Dec 04:54Z.** C6's fix passes its tests (guesses for 6 of 7 jobs, plus a full search-and-restart test on a small molecule) but auto mode blocked the push; C6 has asked the user to approve it. **Do not make new ts_opt guesses from main until that lands.**
- ✅ **soft_scan FIXED (C6, 22 Dec, on ws6-barriers; C2 and C4 may want it).** New guesses for PN1, BN2 and SA1 shuttle keep the intended molecule and H path; PN1_shuttle has restarted from a good guess and runs first.
- ⚠️ SUPERSEDED status, 15 Dec: amm_PA1, BN2, PN1 shuttle (and PA1_NH4, cyanamide_NH4): were mid-Hessian at the pause (PA1 final Hessian row 65/75; BN2 TS step 57; PN1 guess Hessian row 8/108). queue.sh was approved at 23:02Z and is running (HANDOFF a897ab2c, 12-15 23:48). This contradicts the coordinator's "launch awaiting approval".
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

**Second-pass additions (all workstreams, with warnings).**

**Link survival in NH3 (all 18 links; nova/solvolysis/solvolysis.json 3962ab08, also nova/HANDOFF.md C1; B3LYP-D3BJ/def2-TZVP//GFN2 + IEF-PCM (SVP cavity); 240 K, eps 22.4, Pvap 1.03 bar; 1 M standard state; neutral species only; kJ/mol, positive = link survives, negative = solvolysis favoured):**

| link (model compound) | dG (kJ/mol) |
|---|---|
| amide C(O)-N | 3.7 |
| ester C(O)-O | -13.2 |
| thioester C(O)-S | -43.8 |
| siloxane Si-O-Si | 57.3 |
| silazane Si-N-Si | 1.1 |
| disilane Si-Si | -78.3 |
| aminoborane B-N | -7.2 |
| borinate ester B-O | 0.1 |
| sulfonamide SO2-N | -2.6 |
| sulfenamide S-N | -1.4 |
| phosphotriester P-O-C | 10.5 |
| phosphoramidate P-N | -4.3 |
| pyrophosphate P-O-P | -6.0 |
| ether C-O-C | -8.6 |
| amine C-N-C | 2.8 |
| imine C=N | 14.1 |
| amidine | 4.4 |
| phosphazene P=N | -14.4 |

Reading of the NH3 column: ammonolysis is thermodynamically favoured for ester (-13.2), thioester (-43.8), disilane (-78.3), ether (-8.6) and the P=N model (-14.4); roughly neutral for amide (+3.7), silazane (+1.1), sulfonamide (-2.6), sulfenamide (-1.4), phosphoramidate P-N (-4.3), aminoborane B-N (-7.2); siloxane survives (+57.3), imine +14.1, phosphotriester +10.5. Caveats: neutral species only, no ammonium/amide ions; the old "P=N -14" model cleaves the P=N double bond of a phosphorimidate (COP(OC)(OC)=NC) and is a different model from linkchem PN1 (+58.7, section above); the amide and phosphoramidate numbers are small differences of large solvation terms (SD of the TZVP-vs-SVP basis check 0.7 kJ/mol, mean shift -1.9 kJ/mol, max 3.5, n = 94 species-solvent pairs; computed by me from data/pcm_tz vs data/pcm, not in the repo as a table). Ester ammonolysis is thermodynamically favoured here but kinetically very slow: Griffin/Atherton/Page 2013 (nova/solvolysis/kinetics_lit.md 3962ab08): methyl benzoate k = 1.07e-7 s-1, dG-dagger 112.8 kJ/mol; ethyl benzoate 3.36e-8, 115.7; ethyl phenylacetate 1.81e-7, 111.5; 2-methoxyethyl phenylacetate 3.47e-6, 104.2; extrapolated 240 K half-lives for dS-dagger = 0 / -100 J/mol/K: 1.6e4 yr / 850 yr (methyl benzoate), 6.6e4 / 3.6e3 (ethyl benzoate), 8.2e3 / 440, 210 / 11 (methoxyethyl); NH4+ catalysis k = 2.80e-6 M-1 s-1; ethyl acetate no reaction at 130 C in 24 h (k < ~1e-6 s-1, dG-dagger > ~146 kJ/mol). Lipase B (Candida antarctica) is active in neat NH3 at 25 C under pressure; neutral perfluoroalkyl amides form micelles in NH3, ionic surfactants do not (ion pairing) (screen/ammonia_experiments.md, Griffin thesis 2015; 3962ab08).

**Non-H-bond letters and codes computed in NH3-like media (details in section 6.1-6.3):** Hunter H-bond contact in NH3 (240 K) -10.8 kJ/mol best contact (imidazole / TMAO) with NH3 beta_S = 6.5 INFERRED, so UNRELIABLE (sensitivity strong); abiotic-only donors/acceptors -7.4 kJ/mol (nova/codes/hbond.py, hbond.json, hbond_abiotic.json; 3962ab08). Dative pairs die in NH3: BMe3.NMe3 dG_eff +23.1, AlMe3.NMe3 +14.0 kJ/mol (competition between two dative bonds of the same kind; NOTES_dative.md 3962ab08); BMe3.NH3 -31.1 and AlMe3.NH3 -79.9 relative to apolar. Ligand-field redox lock (Cr/Co ammines, section 6.5) has no NH3-specific alternative but needs ammines.

⚠️⚠️ **ALL UNVERIFIABLE (22 Dec, C6).** No geometries or work directories survive for any barrier in this paragraph, here or on main, and none records a final imaginary-mode count. They were produced by the unfixed soft_scan, so there is no way to tell whether each is the intended molecule. **This removes the support for the "no autocatalysis by the core product" conclusion**, which rested on comparing 137 (amidine relay) with 129 (solvent NH3) — both unverifiable. Treat the whole paragraph as provisional, not as evidence either way. Covers NH3+HCN_NH4 176 and cyanoacetylene 169, already rejected on other grounds.

**Autocatalytic network barriers (C6 ws6 and main acn; B3LYP-D3BJ/def2-SVP + PCM TS, TZVP single point, 240 K, 1 M; nova/acn/ts/*.json; 3962ab08, directory 7be06d71):** NH3+HCN shuttle 128.6 kJ/mol (imag. 1079i, k 5.2e-16 s-1, t1/2 ~4e7 yr); NH3+cyanamide 132.2 (1151i; 8.3e-17; ~1e8 yr); formamidine+HCN 138.6 (345i + 92i; 3.4e-18; 2e10 yr); formamidine+cyanamide 148.1 (383i + 100i; 3.0e-20; ~1e12 yr); aminoacrylonitrile imine + NH3 151.1 (6.5e-21); NH3+HCN_amidine 137.2 (converged, 1058i; the unconverged 139.0 is kept as .unconverged1.json). Amidine autocatalysis fails (137 vs 129). Half-lives at 129 kJ/mol: 5e7 yr (240 K), 4e3 (280), 100 (300), 0.8 (330); at 139: 8e9, 3e5, 6e3, 30 (screen/solvent_rerank_2.md): cold NH3 is too slow, hence the warm pressurised ranking. g4h9 network: 47 autocatalytic cores, all amidine/guanidine-carried (guanidine 36/47, formamidine 32/47, 3-iminopropionitrile 17/47); 3 fully downhill, 11 with max step <= +15, 15 <= +30 kJ/mol (best core 4: max step -9). Flux-weighted totals (~-13000) are meaningless. ⚠️ INVALID: NH3+HCN_NH4 176.0 kJ/mol (4-centre artefact, three imaginary modes 1814i/131i/12i) and NH3+cyanoacetylene 168.7 (concerted C-protonation is the wrong mechanism, 80-step limit; real reaction is fast in water per Ferris/Sanchez/Orgel 1968); cationic relays (NH4+, formamidinium, guanidinium) were cancelled for the same flaw. HCN is probably ionised/ion-paired (NH4+ CN-) in NH3: not computed. ⚠️ SUPERSEDED/LOST: the first amm_PA1, SA1, BN2 TS runs (before ts_opt checkpointing, 7be06d71, 15 Dec 00:09) were 60-80% through Hessians and lost (HANDOFF_C0.md aa0acd6b); PN1 was never started (~5.6 GB); replaced by the checkpointed ts_opt runs (only SA1 finished so far).

**Heredity and storage options in NH3-compatible chemistry (section 6.4):** metal-ion processive reader (Cu/Mg) below.

**Processive reader and translation numbers (ws3/main translation, section 6.6; B3LYP-D3BJ/TZVP + PCM(NH3) with SVP cavity, 240 K):** Cu/Mg template error 5e-11 (Cu site) and < 1e-15 (Mg) at 10 mM, 5e-9 / 2e-15 at 300 K, I = 1.000 bit/site; Cu/Ca 100-mer 242 d at 240 K but error 1e-3 (8e-5 at 270 K, 4e-5 at 300 K); Zn/Mg site error 8e-7 (240 K), 1e-5 (300 K), 2.2e3 yr and error 0.18 in the processive table; Cu/Al error 0.25, 6e19 yr; Zn/Al 0.50. ⚠️ UNRELIABLE: Zn, Ca and Cu+ exchange rates are guessed (Zn 5e7 s-1, Ca 5e8 s-1 guessed; Cu+ 1e8 s-1 assumed) and the rest are water k_ex scaled to NH3 (Mg 6.7e5 s-1 at 43.0 kJ/mol, Al 1.29 s-1 at 84.7, Cu2+ 4.4e9, Na 1e9), good to about two decades. Release: per-site affinity needed to beat 35 M NH3 at 10 mM ~16 kJ/mol (20.9 at 1 mM, 11.7 at 0.1 M); a finished 8-site product is stuck (~65 RT, ~7e19 yr at 1 mM); warming 240 to 330 K scales binding only by 0.73, so a temperature cycle cannot release a whole-template product.

**Acid switch results in NH3 (ws4 and main translation; B3LYP-D3BJ/TZVP + PCM(NH3), 240 K):** cluster-continuum MeS-(NH3)3 + NH4+(NH3)4 -> MeSH(NH3)3 + (NH3)5 = -13.5 kJ/mol (bare PCM MeS- -20.4); acetate AcOH(NH3)3: the proton moves to NH3 (ion pairing -5.3); bound letters: Cu-SMe +67, Zn-SMe +96, Mg-OAc +81 kJ/mol, so the switch fails; [MeSH]/[MeS-] ~ 25 x [NH4+]. ⚠️ INVALID: the bare-PCM estimates MeS- + NH4+ -76 and acetate -48 kJ/mol (PCM under-solvates NH4+ by ~55 kJ/mol, acetic acid is levelled by NH3). ⚠️ SUPERSEDED: the early PCM "+11/+25" switch estimates (from the same PCM flaw), replaced by +67/+96/+81.

**Link chemistry at 298 K (same method, linkchem, kJ/mol at 1 M):** BN0 -13.7, BN1 -11.6, BN2 +12.9, PN1 +56.6, PA1 +11.3, PA2 +37.3, SA1 +12.0 (240 K values in the NH3 section above).

**Solvent-screen items specific to NH3 (screen/, 3962ab08):** rank 1 warm pressurised water-poor NH3 280-330 K at 6-20 bar; rank 2 NH3 + hydrocarbon wet-dry interface; NH3/alkane immiscible (delta difference ~14 MPa^1/2, ~13 RT); NH3 + CO2 gives solid ammonium carbamate; oil gives no thermodynamic shelter (x_NH3 0.05-0.17, 0.4-1.5 M in the oil); NH3 on ice dissolves 3.0, 4.5, 7.9 mol ice per mol NH3 at 200, 220, 240 K (violates the water-minor rule; the lead needs a water-poor world); evaporative cycling shifts activity by 4.6 / 9.2 / 13.8 kJ/mol at a_NH3 = 0.1 / 0.01 / 0.001. Physics table (physics.json, [S~] order of magnitude, ⚠️ UNRELIABLE for the charge-code error): copy <= 97.4, gap >= 27.6 kJ/mol, eps 22.4, Gordon G 1.13, Manning net charge 0.19, lB/r 6.2 (charge code internally inconsistent per assumption_review.md).

### 2.2 Liquid HF (273 K, eps about 84)

**Window (recomputed L = 3760):** decay >= 136.9, ligation <= 87.2, ddG >= 26.4, drive >= 39.2 kJ/mol.

**Backbone survival (ws2 solv2/RESULTS.md b61832b4; B3LYP-D3BJ/def2-TZVP//GFN2 + IEF-PCM, 273 K, 1 M, pure-liquid solvent; kJ/mol, negative = hydrolysis/solvolysis favourable):** aminoborane B-N -34 (+H+: -169); phosphoramidate P-N -49 (-183); phosphazene P=N-P -22 (-164); sulfamide S-N +10 (-125); phosphoramidate P-O-C -35 (-104); amide control +37 (-97); urea control +18 (-117); thiazyl S=N +9. "+H+" columns use pK_BH+ with H0 -15.1; error +-1 pK (+-5.2 kJ/mol); the amine leaving group adds about -145 kJ/mol. Caveat: the protonation calibration failed for H2SO4 (section 1.3), so +H+ numbers are relative only.

**Barriers (B3LYP-D3BJ/def2-SVP + PCM, 273.15 K; threshold G_dec >= 134 / 139 / 144 for L = 1e3 / 1e4 / 1e5; ts2/ts/HF_BN_precx.json f02e901b, 12-15 22:04):**

| TS | dG_act vs separated | pre-complex binding | intrinsic barrier | note |
|---|---|---|---|---|
| ⚠️ INVALID: HF_PAO_shuttle (P-O-C) | -7.6 | -15.3 | +7.7 | INVALID (22 Dec, C2): search hit "Maximum iterations reached (80)"; closest of the three (grad rms 3e-5, one mode -505 cm^-1) but not converged. The "FAILS in HF" verdict is WITHDRAWN. Rerunning |
| ⚠️ INVALID: HF_BN_shuttle (B-N) | -4.0 | -89.6 | +85.7 | INVALID (22 Dec, C2): hit the 80-step limit and is not a stationary point (grad rms 9e-4). The "fails" verdict is WITHDRAWN. Rerunning |
| ⚠️ INVALID: HF_PA1_shuttle (P-N) | 198 printed | - | - | INVALID: 0 imaginary modes, and (22 Dec) hit the 80-step limit; not a stationary point (grad rms 5e-4). Rerunning |

This supersedes the coordinator's "pre-complex barrier still needed".

**Letters/readout and switches (C4 ws4, M06-2X + PCM; C10 ws10).** Release by protonation in neat HF (H0 -15.1; via DNA / PhNO2): Cu(I)-MeS- -60/-74; Cu(I)-HS- -128/-143; Cu(I)-imidazole -48/-62; Mg-acetate -76/-91; Mg-imidazole -79/-94 kJ/mol. Conclusion: no letter switches in neat HF; fluoride-buffered HF at H0 about -5 to -7 brings Cu(I)-imidazole and Cu(I)-MeS- to +-20; DNA/PhNO2 spread 15 kJ/mol and constant. ws10: Ca in HF (all FORMAL) imidazole -59.5, AcOH -5.5, MeSH -23.8.

**Verdict.** Ruled out for N-linked and P-O-C backbones (thermodynamic hydrolysis plus barrier too low). Only sulfamide S-N and amide-like links are marginal thermodynamically, with no barrier data. Confidence medium-high for "ruled out" on current link set.

**Open questions.** No valid HF kinetic barrier exists as of 22 Dec: all three are rerunning with convergence checks, so HF is hostile thermodynamically (solvolysis, unaffected) but UNDECIDED kinetically. P-N shuttle v2; whether non-protic-leaving-group links (B-O, Si-O, P-C) survive; fluoride buffering.

**Sources.** ws2 b61832b4 (RESULTS.md, HANDOFF.md), f02e901b; ws4 df3f5777.

**Second-pass additions (all workstreams, with warnings).**

**Link survival in HF (all 18 links; nova/solvolysis/solvolysis.json 3962ab08, also nova/HANDOFF.md C1; B3LYP-D3BJ/def2-TZVP//GFN2 + IEF-PCM (SVP cavity); 273.15 K, eps 84, Pvap 0.48 bar; 1 M standard state; neutral species only; kJ/mol, positive = link survives, negative = solvolysis favoured):**

| link (model compound) | dG (kJ/mol) |
|---|---|
| amide C(O)-N | 37.3 |
| ester C(O)-O | 19.5 |
| thioester C(O)-S | -11.1 |
| siloxane Si-O-Si | -42.3 |
| silazane Si-N-Si | -98.7 |
| disilane Si-Si | -177.2 |
| aminoborane B-N | -34.0 |
| borinate ester B-O | -26.6 |
| sulfonamide SO2-N | 1.9 |
| sulfenamide S-N | 34.3 |
| phosphotriester P-O-C | -17.0 |
| phosphoramidate P-N | -31.6 |
| pyrophosphate P-O-P | -35.4 |
| ether C-O-C | -0.3 |
| amine C-N-C | 11.4 |
| imine C=N | -8.8 |
| amidine | - |
| phosphazene P=N | - |

Reading: HF solvolyses almost everything N- or O-linked (aminoborane -34.0, borinate -26.6, phosphotriester -17.0, phosphoramidate -31.6, pyrophosphate -35.4, disilane -177.2, silazane -98.7, siloxane -42.3, thioester -11.1, imine -8.8); only amide +37.3, sulfenamide +34.3, ester +19.5, amine +11.4, sulfonamide +1.9 and ether -0.3 are marginal or positive. ⚠️ **But the neutral numbers mislead in HF (22 Dec, C2): amide +37.3 ignores protonation. With both the amide and the leaving amine protonated it is about -20 kJ/mol** (C2 estimate from aqueous pKs, NOT computed). Sulfenamide releases methylamine and would need pKBH+ >= about 13.6 to pass. So the two links that looked comfortable in HF probably are not, and for a sound reason independent of the retracted screen: HF protonates both the link and its leaving group. Neutral species only: protonated products are far worse (section above, +H+ column). ✅ DISCREPANCY RESOLVED (22 Dec, C2): neither value is an error. The ws2 model is a phosphon*amidate* (P-CH3), solvolysis.json a true phosphor*amidate* (P-OCH3); the ~17 kJ/mol difference is electronic, not a bug. **Use -31.6 for the backbone.** The same applies to P-O-C (-35 vs -17). ⚠️ INVALID: HF_PA1_shuttle 198 kJ/mol (the TS optimiser fell into a minimum, 0 imaginary modes; v2 pending). Valid HF barriers: P-O-C -7.6 and B-N -4.0 kJ/mol (soft TS, tentative); both fail. Hunter H-bond contacts: none (all bases protonated). Rank 14 in solvent_rerank_2.md (fluorine ~1e-4 of oxygen abundance). MgF2/ZnF2/CuF2 are insoluble in HF (REVIEW_14Dec.md d7defcc4), so metal-ion letters are doubtful.

### 2.3 H2S (200 K, eps 9.3)

**Window:** decay >= 99.7, ligation <= 63.3, ddG >= 19.3, drive >= 28.7 kJ/mol (recomputed).

**Backbone survival (ws2, same method, 200 K):** aminoborane B-N +47; phosphoramidate P-N +24; phosphazene +45; sulfamide +26; P-O-C +46; amide +59; urea +38; thiazyl S=N 0 kJ/mol. All positive (link stable against H2S solvolysis); the least hostile protic solvent in the screen. Caveat: GFN2/DFT thermodynamics only, no barriers.

**Letters and readout (ws10 analysis_ws10.txt eae23010; M06-2X + PCM; kJ/mol bare/cluster-continuum; F FORMAL, * imaginary mode):** Mg acetate -240.9/-243.3*, imidazole -99.3*, AcOH -56.9*, MeSH -20.3*; Zn acetate -192.6/-194.9*, MeS- -199.9/-175.8*F, imidazole -85.7*, HS- -185.3/-195.1*, AcOH -19.0*, MeSH -11.7*; Cu acetate -83.8/-86.1*, MeS- -129.7/-105.6*F, imidazole -49.5*, HS- +3.7/-6.1*, AcOH +9.4*, MeSH -10.3*; Ca all VOID. DFT re-opt (M06-2X/def2-SVP+PCM geometry, GFN2 RRHO, TZVP+PCM single point; 7 of 7 finished): Mg HS- -162.6/-172.4, MeS- -182.4/-158.3F; the DFT parent is 23.4 kJ/mol below the GFN2 parent. This supersedes the coordinator's "Mg-HS-/MeS- void". Reader-speed rows only for H2S (days to 1e41 yr); water k_ex x10^+-2.

**Switches (ws4).** H2S by imidH+ (relative): +47, -58, +63, +172, +107; free letters relative to imidH+: acetate -45.5, MeS- -65.9, HS- -49.6. The imidH+ buffer gives no switch. Aqueous pKa not used (over-extension item 4).

**Folding stand-in.** CH2Cl2 (section 3). Older basin-hopping (H2S proxy): mixPA_BN_one gap 48.1 kJ/mol, 6/6 distinct, pairD 0.58, 2.8 sites/seq; mixPA_BN_caps gap 101; B-N 5.5 sites/seq. Potential energy only.

**Verdict.** Not ruled out; stable links, strong metal binding (letters may bind too strongly; no switch). Low confidence. ws2 ext.py (trace-water hydrolysis in 8 solvents, IL eps 10/12/15) queued, not finished.

**Sources.** ws2 b61832b4; ws10 bd25a666, eae23010; ws4 df3f5777; main foldscreen/FINDINGS.md 3962ab08.

**Second-pass additions (all workstreams, with warnings).**

**Link survival in H2S (all 18 links; nova/solvolysis/solvolysis.json 3962ab08, also nova/HANDOFF.md C1; B3LYP-D3BJ/def2-TZVP//GFN2 + IEF-PCM (SVP cavity); 200 K, eps 9.3, Pvap 0.51 bar; 1 M standard state; neutral species only; kJ/mol, positive = link survives, negative = solvolysis favoured):**

| link (model compound) | dG (kJ/mol) |
|---|---|
| amide C(O)-N | 58.8 |
| ester C(O)-O | 43.3 |
| thioester C(O)-S | 12.6 |
| siloxane Si-O-Si | 51.3 |
| silazane Si-N-Si | -5.0 |
| disilane Si-Si | -85.7 |
| aminoborane B-N | 46.9 |
| borinate ester B-O | 54.1 |
| sulfonamide SO2-N | 23.8 |
| sulfenamide S-N | -45.8 |
| phosphotriester P-O-C | 48.2 |
| phosphoramidate P-N | 33.0 |
| pyrophosphate P-O-P | 34.3 |
| ether C-O-C | -26.6 |
| amine C-N-C | -15.7 |
| imine C=N | 33.5 |
| amidine | -12.6 |
| phosphazene P=N | -92.0 |

Reading: H2S is the most benign protic medium in the 7-solvent screen: amide +58.8, ester +43.3, thioester +12.6, siloxane +51.3, aminoborane +46.9, borinate +54.1, phosphotriester +48.2, phosphoramidate +33.0, pyrophosphate +34.3, sulfonamide +23.8, imine +33.5 survive; sulfenamide -45.8, ether -26.6, amine -15.7, amidine -12.6, silazane -5.0, disilane -85.7, phosphazene P=N -92.0 do not. Two caveats: (1) neutral species only, and H2S can acid-protonate nothing (pKa too high), which is why the numbers are so positive; (2) ws2 table in section 2.15 has different values for the same links (e.g. P-N +24 vs +33.0 here, B-N +47 vs +46.9) from a different model set. Hunter contact in H2S (200 K) -22.7 kJ/mol (abiotic donors/acceptors -16.3; hbond.json, 3962ab08). Window at 200 K: copy <= 80.9, gap >= 23.0 kJ/mol; Gordon G 0.88 (physics.json). ⚠️ SUPERSEDED: the ws3 aqueous-pKa switch (MeS- + H2S pKa 10.3 vs 7) was removed in ws10 (bd25a666). Ca/Mg in H2S: C10's GFN2 geometry for H2S-Ca collapsed and is marked VOID (⚠️ INVALID energy, see section 9).

### 2.4 SO2 (240 K)

**Window:** same as NH3 240 K (76.4 / 120.0 / 23.2 / 34.4, recomputed).

**Backbone survival (ws2):** link table (DFT, 240 K) and SO2 insertion/metathesis kJ/mol: B-N +28; P-N +19; P-O-C +46; S-N +90; phosphazene metathesis -129; thiazyl metathesis -48; N-H insertion +47; B-N Lewis adduct +7; Me3N adduct -51. So SO2 attacks P=N (metathesis) and thiazyl; B-N and P-N insertions are uphill but small.

**Letters (ws10):** SO2 240 K Cu acetate -86.1/+44.0*, imidazole -98.0F, AcOH -36.4*; Mg/Zn/Ca VOID/UNBOUND. DFT re-opt Zn: acetate -216.5/-86.4*, imidazole -121.3*F, AcOH -56.5*. A 130 kJ/mol bare-vs-cluster gap for Cu acetate remains. SO2 Ca/Mg stay untested.

**Folding stand-in.** Acetone (section 3).

**Verdict.** Phosphazene and thiazyl are out; B-N / P-N / sulfamide ambiguous. Low confidence.

**Sources.** ws2 b61832b4; ws10 bd25a666, eae23010; ws8/ws1 folding.

**Second-pass additions (all workstreams, with warnings).**

**SO2 items from the second pass.** nonhb screen: SO2 as a partner gives enormous contact exchanges (thiadiazole+SO2 -47.5, triazine -42.0, NMe3 -84.9, pyridine -70.6, SO2-SO2 -128.2 kJ/mol; GFN2-xTB, ALPB hexane stand-in, 10 starts, nova/nonhb/analysis.txt 3962ab08). ⚠️ UNRELIABLE: these SO2 rows are an xTB artefact (SO2 dimer -128 and NMe3.SO2 -85 against ~-40 kJ/mol experimental gas dH for the amine adduct); they were excluded pending DFT. Dative codes in SO2: NMe3.SO2 binds weakly (+59.2 kJ/mol dG_eff at 1 M; pyridine.SO2 +173.8 per file; NOTES_dative.md), so SO2 acts as a Lewis acid that binds amines (R3N.SO2 ~40-50 kJ/mol [S~], inorganic_and_unusual.md, itself ⚠️ SUPERSEDED as an absolute-bar document). Hunter contact in SO2 (250 K) -13.2 kJ/mol (hbond.json). Window at 250 K: copy <= 101.5, gap >= 28.7 kJ/mol; Gordon G 0.77. Claus-type reaction SO2 + HS- (ws3 flagged; REVIEW_14Dec.md d7defcc4). Rank 9 in solvent_rerank_2.md. ⚠️ INVALID: C10's GFN2 geometries for SO2-Mg/Zn/Ca collapsed (VOID rule added in analyze2.py).

### 2.5 H2SO4 (298 K, eps about 100)

**Window:** decay >= 149.6, ligation <= 95.4, ddG >= 28.8, drive >= 42.8 kJ/mol (recomputed).

**Backbone survival (ws2; kJ/mol at 298 K):** aminoborane +27 (+H+ -102); phosphoramidate P-N +38 (-91); phosphazene -32 (-169); sulfamide +93 (-36); P-O-C +37 (-20); amide control +89 (-40); urea +64 (-65); thiazyl +45. With protonation at H0 -12.0 (error +-5.7 kJ/mol) all amine-leaving-group links hydrolyse (amine leaving group adds about -129). The H2SO4 protonation calibration FAILED (max error 110 kJ/mol; ws2 prot2_calib.json 02dd95f4); SVP re-opt only 2 of 10 species done (prot2_reopt.py). Caveats: Pvap 1e-9 bar (+-6); H2SO4 oxidises and sulfonates; the ws4 acid-switch calibration disagreed by 230 kJ/mol between the two references, so no conclusion.

**Verdict.** Ruled out for the tested links. Sulfamide and amide are the least bad but need a barrier. MIT_solvents.md (3962ab08): H2SO4 stability reviewed (Bains, Petkowski, Seager). Confidence medium.

**Sources.** ws2 b61832b4, 02dd95f4; ws4 df3f5777; main lit/MIT_solvents.md.

**Second-pass additions (all workstreams, with warnings).**

**H2SO4 items from the second pass.** Container 2's first protonation calibration (B3LYP/M06-2X cluster-continuum in H2SO4; transcript only, not in repo files in this form): calculated vs expected protonation of water +101 vs -59, acetone +37 vs -27, nitrobenzene +104 vs -3 kJ/mol; errors +64 to +160, not constant. Two causes named: in several neutral base + H2SO4 complexes the proton had already moved to the base during optimisation (ion pair pulled apart), and HSO4- with one explicit H2SO4 is under-solvated. ⚠️ INVALID: every H2SO4 protonation number from that run. ⚠️ UNRELIABLE: its repo successor (prot2.py, n = 3 explicit H2SO4, calibrants water -1.74, acetone -7.2, nitrobenzene -11.38, N-methylacetamide -0.42, 1,3-dimethylurea 0.1 as pKBH+ literature values) also fails (section 1.3, max error 110 kJ/mol). The fix in use: for amine leaving groups use dG = 2.303 RT (H0 - pKBH+) with H0 = -12.0 (H2SO4) and -15.1 (HF), error +-1 pK (transcript only); methylamine pKaH 10.6 gives 22-25 pK units of driving force, so protonation is certain. Hunter contacts: none (bases protonated). Literature: Bains/Petkowski/Seager show amino acids unreactive in 98%/81% D2SO4 for 4 weeks (11 of them; Trp degrades), nucleobases stable 1 yr, PNA < 28.6% degraded over >= 14 days at room temperature (section 7). Window 330 K: copy <= 134.8, gap >= 37.9; G 1.46. Rank 11. Lyonium is not 1 M ([H3SO4+] ~0.02 m, REVIEW_14Dec.md), so the "+H+" columns are an upper bound for hostility.

### 2.6 Liquid sulfur (S8) and polysulfide melts (C9, ws9-sulfur; T 400 / 500 K)

**Window:** 400 K decay >= 201.7, ligation <= 129.0, ddG >= 38.7, drive >= 57.4; 500 K 253.1 / 162.2 / 48.4 / 71.7 kJ/mol (recomputed).

**Thermodynamics (DFT, B3LYP-D3BJ/def2-TZVP//GFN2 + RRHO + ALPB(CS2) stand-in, 1 M; SUMMARY.md 65ba610b; kJ/mol at 400 / 500 K):**
- PMe3 -> Me3P=S -102.5 / -101.5; P(OMe)3 -106.9 / -103.7; P(NMe2)3 -113.6 / -111.7 (S insertion into P(III) is very favourable).
- B-H -> B-SH -70.3 (H3B.NMe3) and -77.4 / -77.8 (H2B=NMe2).
- 2 Me2NH -> Me2NSNMe2 + H2S +93.7 / +96.2.
- MeSSMe -> MeSSSMe -1.9 / -0.8; -> MeSSSSMe -1.0 / -0.5.
- Me3N -> Me3N+-S- +91.7 / +93.8; Me2S -> Me2S=S +48.8 / +49.5; MeSCN -> MeSSCN +18.2 / +18.8.
⚠️ UNRELIABLE (GFN2 sign wrong; DFT replaced it): - Phosphazene metathesis 2 Me3P=NMe -> 2 Me3P=S + MeN=S=NMe -33.5 / -38.8 (GFN2 +54.6 / +49.3: GFN2 sign is wrong).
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
⚠️ SUPERSEDED: - Early GFN2 (NOTES.md 9fcff812): PMe3 -55.6 (400 K), P(OMe)3 -10.3 (artefact), phosphazene +47/+40. Superseded by DFT.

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

**Second-pass additions (all workstreams, with warnings).**

**S8 items from the second pass.** Hunter contact in S8 (400 K) -23.8 kJ/mol (abiotic -17.8); window 400 K: copy <= 164, gap >= 45.9; G 1.15. Cellmodels: S8 {MeOtBu, Me3N, MeSCN, isobutyl} letter set 0.2 RT worst swap; the S8 constancy swap with the a/p/b/s set is 9 RT. ⚠️ RETRACTED: the earlier "S8 hopeless" verdict (cellmodels RESULTS f316feb5), based on E_coh fitted at 298 K and applied 3-6x outside range; the C9 DFT results above replace it (S8 fails P(III) -103 to -114 kJ/mol, B-H -70 to -77, S-S homolysis 69-101 << 202 for the backbone bond; passes phosphoramidate P-N +68, N-H +94-102, letters >= +18). ⚠️ UNRELIABLE: ALPB(CS2) is the S8 proxy (CS2 solvation is unphysical in foldscreen: peptide -416 vs -270 kJ/mol in MeCN, runs moved to res_bad). SMD parameters used for S8 (n 1.87, gamma 86.4 cal/mol/A2, eps 3.5) are outside the fitted range of SMD (over-extension item 2). Liquid sulfur window 388-432 K (inorganic_and_unusual.md, superseded document, still the only window estimate).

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

**Second-pass additions (all workstreams, with warnings).**

**Second pass.** Role in the rankings: chloride/chloroaluminate/polysulfide fluxes rank 4 as GENE medium (not for proteins) in solvent_rerank_2.md; chloroaluminate 450 K window: copy <= 185, gap >= 51.7; Gordon G 2.18. The assumption review flagged that the melt screen used the wrong physics for Debye length (assumption_review.md). Low-melting inorganic solvents (chloroaluminate 360-450 K, nitrate 390 K, thiocyanate 420-450 K, polysulfide 450-550 K, hydroxide 443 K) are the only ones compatible with frustrated-lattice cation-pattern copying (Ea_bulk >~ 47 RT: halides 250-380 K; sulfides 400-650 K; oxides 650-1000 K) (nova/heredity/FINDINGS.md, section 6.4). Lewis-acid attack on P=O at NaAl2Cl7 stands as the chemical risk. Hot melt solubility: not computed.

### 2.8 K2S5 melt (500 K)

⚠️ UNRELIABLE: Same protocol but GFN1-xTB (`--gfn 1`; GFN2 K2S5 blew up in step 1); 6 units. Results: aminoborane B1-K 2.89 A; phosphazene only C8-K/H-K contacts; phosphoramidate O2-K 2.81 A, O4-K 2.83 A; thiazyl_phos FAILED repeatedly at 2 ps ("piece stopped early (1 frames)"). No backbone bond broken in the three finished jobs. GFN1 is not validated for polysulfide; window at 500 K as for S8 (253.1 / 162.2). Low confidence. Source: ws0-melt 3dffcd25, dc3b04a8.

**Second-pass additions (all workstreams, with warnings).**

**Second pass.** ⚠️ UNRELIABLE: the K2S5 melt used GFN1-xTB for all three jobs because GFN2 blew up in step 1; thiazyl_phos failed repeatedly at 2 ps; so no statement about backbone stability in K2S5 can be made beyond "contacts only". Polysulfide 450-550 K rank 4 (gene medium) and thiocyanate / NH4SCN-NH3 melt option (rank 7, redox-locked metal sequences) in solvent_rerank_2.md.

### 2.9 Liquid N2 (77 K)

**Properties:** delta 11.9, Vm 34.7, rho 0.808 (section 1.2). Window (L = 3760): ligation <= 23.8, decay >= 37.8, ddG >= 7.4, drive >= 11.0.

**Links (C7, ws7-cold, summary_dative.txt 6ac06e05; CP-MP2-corrected B3LYP-D3BJ dative bond energies, PCM electrostatics only):** floors floor_slow 37.8 / floor_fast 17.2 / ceil_perm 43.5 kJ/mol; ddG_min 7.4. Strict IN: OMe2-BF3 41.5, SMe2-AlMe3 43.0, SMe2-GaMe3 43.5, MeCN-GaMe3 38.8, OMe2-GaMe3 39.1. Letter set with fast floor: {BMe3:SMe2 18.8, BF3:OMe2 41.5}, margin 17.0. NMe3/BMe3 exchange is interchange: electronic hump +26 over separated (+34 over encounter complex), upper bound; dG_ex 38.6 at 77 K. Lifetime NMe3-BMe3 (N2): 1.0e18 yr dissociative, 2.2e9 yr at 1 mM free base, 2.2e6 yr at 1 M (summary_lifetimes.txt fbdfc1c2). ⚠️ **Correction (22 Dec, C7):** it had reported that free base does not shorten the life of BULKY boron links; the scans do not show that, so treat it as OPEN. The humps are upper bounds, so real exchange barriers may be lower and these lifetimes shorter. Al/Ga and BF3-ether links swapping almost instantly still stands.

**Free-base ceiling on dative links (C7, 22 Dec, RESULTS §4c on ws7-cold; copycycle model, 10 mM monomer).** Whether free base kills a dative link depends on the LIGATION MECHANISM, and the two cases differ qualitatively:
- **Slow ligation, free base as a separate species.** The exchange barrier must beat floor + RT ln[B]: 34.8 kJ/mol at 77 K for 10 mM base. Me3N-BMe3 (38.6) hits its ceiling at about 4 M, a margin of only 4 kJ/mol against a barrier uncertain to ±10-15, so **undecided**. No bulky boron link sits inside the 77 K window at all. At 94 and 111 K none shows a ceiling on the best estimate, but shift the barrier by -15 and quinuclidine-BMe3 falls to about 3e-5 M and Me3P-BF3 to about 0.02 M.
- **Barrierless ligation, the free base being the monomers' OWN base end.** [B] then scales with monomer, so **the concentration cancels** and the barrier need only exceed 14.3 / 17.6 / 21.1 kJ/mol at 77 / 94 / 111 K. Boron-amine and boron-phosphine links clear that by 24 or more. Et3N-GaMe3, Me2S-GaMe3, Me2S-AlMe3 and Me2O-BF3 fail by 13-15.

**So free base is a hard ceiling for boron links only if ligation has to be slowed** (capped monomers, for instance). This makes the cold-liquid architecture question concrete: whether the design needs a slow, controlled joining step decides whether its own base groups poison its links.

❗ **Al, Ga and BF3-ether free-base failures are ON HOLD (C7, 22 Dec): small-basis artefact at least for Me2O-BF3; see section 9.3.** ⚠️ **And "upper bound" for the humps holds only within B3LYP (C7).** MP2 strengthens the Me3N-BMe3 bond by 19 kJ/mol, so the real exchange barrier could be higher as well as lower, and the 2.2e9 yr lifetime could be wrong in either direction. An MP2 check of that hump is queued. **The MP2 shift is NOT uniform (C7, 22 Dec):** over 46 links it runs from -17 to +19 kJ/mol on the bond, and the +19 is specific to trialkylamines on BMe3/BEt3. For the four links that fail the barrierless case it is Et3N-GaMe3 +2.0, Me2O-BF3 -3.5, Me2S-GaMe3 -5.1, Me2S-AlMe3 -7.2, so there is no sign MP2 rescues them by the 13-15 they need. These are bond shifts, not barrier shifts, so the four are "very likely out" rather than settled; a direct MP2 check of the Me2O-BF3 hump is queued beside the Me3N-BMe3 one.

C7 is NOT affected by the soft_scan bug:  exchange.py builds its own guess, and the bonding was checked in every frame of all 12 finished scans.

❗ **WITHDRAWN 22 Dec (C5): the engineered-design chi and delta values here, including siloxane:SiMe3:L4 (chi N2 0.31, delta 11.4), are wrong; see section 9.2.** **Solubility:** delta window 8.9-14.9 (l12 = 0), 10.0-13.3 (l12 = 0.023). A1-A6 chi 0.94-4.05 (all fail; A5 best 0.94 at lowest l12). Engineered siloxane:SiMe3:L4 chi 0.31 (marginal, margin +0.19). Property constancy worst swap 23 RT, best matched set 2.0 RT (SMD, qualitative).

**Verdict.** Links feasible, but less securely than this section read before 22 Dec: the free-base protection of bulky boron links is now open, not established. Solubility: ❗ the engineered designs now FAIL in N2 too (C5, 22 Dec, provisional; section 9.2); no folding in N2 (frozen). Low confidence. Sources: ws7 6ac06e05, fbdfc1c2; ws5 b8d65999.

**Second-pass additions (all workstreams, with warnings).**

**Second pass.** Hunter contact in N2 (77 K) -38.3 kJ/mol (abiotic -29.7); window 77 K: copy <= 30.5, gap >= 8.8 kJ/mol; G 0.27. Cellmodels (cold liquids, L = 1e4): max ligation 23 kJ/mol, decay >= 38; constancy worst swap 23 RT (a/p/b/s set) and a fix set at 2.0 RT. Coldest workable temperature for a copy barrier of 40/60/80/100 kJ/mol: 101/150/198/247 K (assumption_review_2), so 77 K only supports barriers < ~25 kJ/mol. Shape-letter screen: section 2.12.

### 2.10 Liquid CH4 (94 K and 111 K)

**Properties:** delta 14.8 (94 K), 13.9 (111 K); Vm 35.9 / 37.9. Window (recomputed): 94 K 29.2 / 46.3 / 9.1 / 13.5; 111 K 34.6 / 54.8 / 10.7 / 15.9 kJ/mol.

**Links (C7):** 94 K floors 46.3 / 21.2 / 53.3, ddG_min 9.1; 111 K 55.1 / 25.4 / 63.5, ddG_min 10.8. Strict IN at 94 K: PMe3-BF3 51.4, py-BMe3 47.5, PEt3-BMe3 50.7, SMe2-BCl3 51.2. At 111 K: quin-BMe3 63.1, PEt3-GaMe3 61.9, NEt3-GaMe3 57.5, PMe3-BEt3 56.8, py-BEt3 55.3. Letter sets: 94 K {BCl3:SMe2, BF3:OMe2} margin 14.8; 111 K {AlMe3:MeCN, BCl3:SMe2} 15.9 (plus two others at 14.9). Exchange: quin/BMe3 dG_ex 60.3 at 111 K (hump >= +40 at 2.8 A); NEt3/GaMe3 6.3 (flat, associative 5-coordinate Ga). Lifetimes: NEt3-GaMe3 7.1e6 yr dissociative but 8.35e-15 yr (about 2.6e-7 s) at 1 mM free base; quin-BMe3 3.2e9 yr -> 3.1e9 yr (1 mM) -> 1.36e8 yr (1 M). Lifetime depends strongly on free-base concentration. Caveats: Al/Ga treated as monomers though AlMe3 dimerises (about 40 kJ/mol per Al); imaginary modes remain for PMe3-AlMe3, PMe3-GaMe3, OMe2-GaMe3, 26lut-AlMe3, py-AlMe3; B3LYP underbinds N-B by about 20 kJ/mol (CP-MP2 corrected, +-8).

**Solubility:** delta window CH4 94 K 13.0-16.0, 111 K 11.5-15.7 (l12 = 0.02). A5 passes (chi 0.41 / 0.42 / 0.404 and 0.415 recomputed); A2 0.62/0.55, A3 0.80/0.69 fail. A4 constancy worst swap 19 RT; best matched set 1.6 RT. Engineered siloxane L4 0.85 (94 K) and 0.51 (111 K): fail.

**Verdict.** The most coherent cold-solvent candidate: A5 n-butylphosphazene backbone is soluble, dative links are in window at 94 and 111 K. But A5 links (P=N, not dative) have no barrier data and the 77-111 K folding/mobility is unknown. Low-medium confidence. Sources: ws7, ws5.

**Second-pass additions (all workstreams, with warnings).**

**Second pass.** Hunter contact in CH4 (94 K) -40.0 kJ/mol (abiotic -31.2); cellmodels L = 1e4 at 111 K: max ligation 34, decay >= 56; constancy worst swap 19 RT, fix set 1.6 RT; chi table delta2 = 19/21.5/24: 1.5/2.9/4.7. ⚠️ UNRELIABLE: Hunter contacts are calibrated on room-temperature solvents and the huge negative apolar numbers come from the alpha/beta of alkanes (assumption_review.md); the wobble errors 1e-12 to 1e-69 are artefacts (errors 1e2-1e4x too small).

### 2.11 Liquid C2H6 (94 K and 184 K)

**Properties:** delta 19.1 (94 K), 15.5 (184 K). Window 184 K (recomputed): ligation <= 58.2, decay >= 91.6, ddG >= 17.8, drive >= 26.4.

**Links (C7):** 184 K floors 91.6 / 42.5 / 105.3, ddG_min 17.8. Strictly none in window ("in*" fast-floor only; quin-BF3 104.4 IN; NMe3-BF3 91.0 just below the floor). BH3 adducts are permanent (89-153) below 184 K. NEt3-BMe3 is 25 weaker than NMe3; 2,6-lutidine-BMe3 gives no adduct (-22.5 at 77 K). Letter sets: {BH3:SMe2 82.4, AlMe3:MeCN 46.5} margin 18.3 (min 17.8); {BF3:THF, BH3:SMe2} 20.6.

**Solubility:** 94 K no backbone passes (l12 <= 0.01 needed; benzene l12 0.037, CO2 0.172 measured). 184 K: A2 0.39, A3 0.47, A5 0.34 pass; others 0.53-0.57. A4 constancy 12 RT worst, best set 1.1 RT.

**Verdict.** Warmer C2H6 is a better solvent for backbones but its link window is the weakest. Low confidence. Sources: ws7, ws5.

**Second-pass additions (all workstreams, with warnings).**

**Second pass.** Hunter contact in C2H6 (94 K) -41.0 kJ/mol (abiotic -32.1); stereo/tacticity code error 6e-3 at 94 K for ddG 4 kJ/mol (assumption_review_2); isotope letters rejected (error 0.48-0.50); cellmodels C2H6 184 K L = 1e4: ligation <= 57, decay >= 93, constancy 12 RT (fix set 1.1 RT); chi table 184 K 0.9/1.8/3.1 and 94 K 0.9/1.3/2.5 for delta2 = 19/21.5/24. Heredity: stacking letters at 94-300 K (section 6.4) give zero heritable types in real xTB blocks; cyanoacetylene self-pairing is the only shape-letter result (section 2.12).

### 2.12 Titan mixtures (CH4/C2H6, 94 K)

Delta 14.6 (CH4-rich), 16.6 (mixed), 18.2 (C2H6-rich); Vm 37.4 / 40.9 / 44.5 cm3/mol. Window follows 94 K. A5 passes in CH4-rich; C2H6-rich fails (section 2.11). Solid CO2 solubility l12 0.156-0.172 means CO2 as a co-solvent is poor. No dedicated link or readout runs beyond C7. Source: ws5 tables_eng.md b8d65999.

**Second-pass additions (all workstreams, with warnings).**

**Titan shape letters (nova/titan/shape_letters.json, 3962ab08; GFN2-xTB gas and ALPB hexane, 12 random starts; contact exchange w = E_AB + E_SS - E_AS - E_BS, kJ/mol, S = ethane):** letters benzene c1ccccc1, toluene, cyclohexane, n-hexane, neohexane CC(C)(C)CC, cyanoacetylene C#CC#N, ethane. Gas: benzene-nhexane -2.4, toluene-cyanoacetylene -3.6, cyanoacetylene self -5.3 (gap 1.74, error 0.108 at 94 K); ALPB hexane cyanoacetylene self -5.7 (gap 3.60, error 0.010); all other gaps 0.0005-1.3 kJ/mol (errors 0.19-0.999). ⚠️ UNRELIABLE: large positive entries for cyclohexane (benzene-cyclohexane +20.1/+22.2, cyclohexane-cyclohexane +21.7/+21.9, toluene-cyclohexane +19.6/+20.8) are unexplained, probably a contact-search artefact. Verdict: apolar shape letters are weak except cyanoacetylene self-pairing; stereo/shape letters in cold liquids need rigid frames (assumption_review_2). Titan template-release paradox is wrong: 1000-letter unzipping ~100 s at 94 K at 15 kJ/mol/letter; seasonal swing 2-3 K is ~3% of T (< 10% needed for temperature release) and barriers <= 31 kJ/mol (rank 12). Titan lead in inorganic_and_unusual.md (superseded document): topochemical diacetylene photopolymerisation. Hunter: benzene -28.7, toluene -28.2 kJ/mol (room-temperature contact values). ⚠️ SUPERSEDED: the early CO2-derived l12 0.157/0.16 applied to hydrocarbon-like solutes (section 1.4).

### 2.13 Liquid CO2 (220-280 K)

**Properties:** delta 18.8 / 15.9 / 11.7 (220 / 250 / 280 K). Windows (recomputed): 220 K 69.9 / 109.8; 250 K 79.6 / 125.1; 280 K 89.5 / 140.4.

**Links (ws2):** CO2 insertions/metatheses (kJ/mol, 240 K): B-N +24; P-N +15; P-O-C +52; phosphazene aza-Wittig -72; thiazyl metathesis -2. Carbamic N-H: B-N +60, P-N +36, S-N +47, amide +61, urea +28, MeNH2 +2. Caveat: neutral rows underestimate ammonium carbamate salt formation, which precipitates in liquid CO2.

**Carbamate switch (ws4, eps 1.6, 240 K; CO2 / NH3, kJ/mol):** C1 MeNH2 -> carbamic acid -3.6 / -3.5; C2 2 MeNH2 -> ammonium carbamate ion pair -29.5 / -18.0; C3 Me2NH -2.4 / -1.6; C4 imidazole N-carboxylation +50.7 / +61.4; C5 phosphoramidate N +27.5 / +33.1; C6 sulfamide N +41.8 / +50.8; C7 MeSH S +47.8 / +50.4. A reversible CO2 switch exists on amines.

**Solubility:** A1-A6 chi 1.57-1.88 at 250 K (all fail; l12 = 0.16 from CO2(s) in alkanes); delta windows empty at l12 = 0.16; constancy worst swap 8 RT. Verdict: poor for these backbones; may serve as reagent/switch. ws5 rx reactive MD: only checkpoints for CO2, no results.

**Second-pass additions (all workstreams, with warnings).**

**Second pass.** Hunter contact in CO2 (260 K) -19.2 kJ/mol (abiotic -14.0); window 260 K: copy <= 105.7, gap >= 29.9; G 0.26. cellmodels: CO2 constancy 8 RT, fix set 0.7 RT; chi (delta2 19/21.5/24) 2.2/2.9/3.8. Dative adducts in supercritical/liquid CO2: eps 1.6 stand-in (dative.py). ⚠️ UNRELIABLE: l12 = 0.16 derived from CO2(s) in C2H6/CH4 (0.172/0.156, JPL Titan report) was applied to non-hydrocarbon backbones (over-extension item; measured aromatics in C2H6: 0.037/-0.011/0.023); N2 values 0.020-0.023. Amines + CO2 -> carbamates (reversible; ws4 carbamate.py); NH3 + CO2 -> solid ammonium carbamate.

### 2.14 Water (minor role)

Allowed only in small amounts. Roles in the files: trace-water hydrolysis of every link (ws2 ext.py, 8 solvents, queued, not finished); water as a ligand (NH3 table: H2O exchange +13 to +44 kJ/mol, so water does not displace NH3 at metals); water k_ex only as Arrhenius-scaled ranges (x10^+-2). assumption_review_2 A1: an NH3 sea on ice dissolves 3-8 mol ice per mol NH3, so a water-poor world is needed. H2O is also one of the seven protic solvents in the link-survival screen (below).

**Second-pass additions (all workstreams, with warnings).**

**Link survival in H2O (all 18 links; nova/solvolysis/solvolysis.json 3962ab08, also nova/HANDOFF.md C1; B3LYP-D3BJ/def2-TZVP//GFN2 + IEF-PCM (SVP cavity); 298.15 K, eps 78.4, Pvap 0.0317 bar; 1 M standard state; neutral species only; kJ/mol, positive = link survives, negative = solvolysis favoured):**

| link (model compound) | dG (kJ/mol) |
|---|---|
| amide C(O)-N | 22.3 |
| ester C(O)-O | 4.5 |
| thioester C(O)-S | -26.2 |
| siloxane Si-O-Si | 12.1 |
| silazane Si-N-Si | -44.6 |
| disilane Si-Si | -122.5 |
| aminoborane B-N | -14.0 |
| borinate ester B-O | -6.5 |
| sulfonamide SO2-N | 0.9 |
| sulfenamide S-N | 27.1 |
| phosphotriester P-O-C | 0.2 |
| phosphoramidate P-N | -14.4 |
| pyrophosphate P-O-P | -18.9 |
| ether C-O-C | 6.6 |
| amine C-N-C | 18.4 |
| imine C=N | -1.0 |
| amidine | -47.9 |
| phosphazene P=N | -131.0 |
**Link survival in MeOH (all 18 links; nova/solvolysis/solvolysis.json 3962ab08, also nova/HANDOFF.md C1; B3LYP-D3BJ/def2-TZVP//GFN2 + IEF-PCM (SVP cavity); 298.15 K, eps 32.7, Pvap 0.169 bar; 1 M standard state; neutral species only; kJ/mol, positive = link survives, negative = solvolysis favoured):**

| link (model compound) | dG (kJ/mol) |
|---|---|
| amide C(O)-N | 13.0 |
| ester C(O)-O | -4.3 |
| thioester C(O)-S | -35.1 |
| siloxane Si-O-Si | 16.3 |
| silazane Si-N-Si | -40.6 |
| disilane Si-Si | -118.7 |
| aminoborane B-N | -11.7 |
| borinate ester B-O | -4.3 |
| sulfonamide SO2-N | -0.3 |
| sulfenamide S-N | 18.2 |
| phosphotriester P-O-C | -4.3 |
| phosphoramidate P-N | -19.1 |
| pyrophosphate P-O-P | -23.1 |
| ether C-O-C | -4.3 |
| amine C-N-C | 7.4 |
| imine C=N | 10.5 |
| amidine | 11.6 |
| phosphazene P=N | - |

Reading (H2O and MeOH columns were reported missing in the first pass; they are in solvolysis.json): water hydrolysis is favoured for thioester (-26.2), silazane (-44.6), disilane (-122.5), aminoborane (-14.0), phosphoramidate (-14.4), pyrophosphate (-18.9), phosphazene (-131.0), amidine (-47.9); amide +22.3, siloxane +12.1, sulfenamide +27.1, amine +18.4, ether +6.6, ester +4.5 survive. MeOH is similar but milder (aminoborane -11.7, phosphoramidate -19.1, amide +13.0). Consequence: trace water (small amounts allowed) would hydrolyse B-N, P-N, P-O-P and P=N backbones thermodynamically in all solvents, so kinetics (barriers) must protect them; ws2 ext.py (8 solvents, trace-water hydrolysis) is queued, not finished. Water window 298 K: copy <= 121.5, gap >= 34.2; G 2.74.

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

### 2.16 Liquid HCN (280 K, eps 115)

Only computed as part of the 7-solvent solvolysis screen (section 2.15; B3LYP-D3BJ/TZVP//GFN2 + IEF-PCM, 1 M, 280 K, Pvap 0.51 bar) and in the ws2 table (HCN column). Benign for B-N (+49.9), P-N (+47.2), P-O-C (+61.8), P-O-P (+43.1), siloxane (+42.5), amide (+69.7), SO2-N (+60.2), borinate (+57.2); hostile to ether (-98.7), amine (-86.9), sulfenamide (-69.4), imine (-45.4), disilane (-92.2), silazane (-13.9). ⚠️ UNRELIABLE: neutral species only; amines catalyse HCN oligomerisation (so any amine-bearing link/letter is unsafe), and HCN is probably ion-paired with NH3/amines. Dipole/eps 115 is the PCM value used; no letters, switches or barriers were run in HCN. HCN is also the monomer of the NH3 amidine network (section 2.1). Hunter: HCN -5.2 kJ/mol at 280 K.

### 2.17 Liquid hydrazine (N2H4, 298 K, eps 51.7)

Only in the solvolysis screen (section 2.15) and ws2 table. Hydrazine attacks B-N (-8.3), sulfonamide (-10.6), amide (-8.8), ester (-26.4), thioester (-57.1), ether (-30.0), imine (-33.4); survivors: siloxane +60.5, phosphotriester +13.9, phosphazene +11.3. Hunter -4.0 kJ/mol. Gordon G 2.10 (physics.json, [S~]). Not carried further.

### 2.18 Methanol and formamide (protic organics)

Methanol (298 K, eps 32.7): solvolysis column in section 2.14 (all P-N, B-N, P-O-P links solvolysed; amide +13.0, siloxane +16.3); Hunter contact -7.4 kJ/mol. Formamide (276-483 K) is ranked 3 in solvent_rerank_2.md; ws2 table values (HCONH2 column, section 2.15 above: B-N +27, P-N +38, P=N +72, S-N +47, amide +50) show links survive thermodynamically; formamide window 1.70 G (physics.json). Formamide is also the amidine-network neighbour (formamidine). No letters/readout/barriers were run.

### 2.19 Molten-salt and mixed-NH3 options that appear only in the reviews

assumption_review_2.md and solvent_rerank_2.md name, without simulations: NH4SCN-NH3 (rank 7, redox-locked metal sequences), KSCN melt (445 K), thiocyanate melts, polysulfide 450-550 K, chloride eutectics, nitrates (390 K), bisulfates, hydroxide (443 K), urea/ammonium-formate melts (Hunter contact urea melt -2.0), formic acid azeotrope (x = 0.57), propane/butane, methylamine, nitrile phases (rank 5; MeCN contact -12.2), SiCl4 (-23.6) and PCl3 (-21.2), CS2 (-31.9), siloxane oil (-24.6), HCl, hot/supercritical NH3. Only the LiKNO3 eutectic was built as an MD box (26 Li+ 34 K+ 60 NO3- at 420 K, rho 1.90, ws5 common.py; no results in the files). FLiBe fluoride melts and carbonate/silicate melts for molecular codes are "ruled out" in the superseded inorganic_and_unusual.md (relative rule later reopened melts as gene media only).

---

**Second-pass additions (all workstreams, with warnings).**

**Unified 7-solvent screen (solvolysis.json, 3962ab08; supersedes the "H2O and MeOH not found" remark above):**

| link | H2O | NH3 | HF | H2S | MeOH | HCN | N2H4 |
|---|---|---|---|---|---|---|---|
| amide C(O)-N | 22.3 | 3.7 | 37.3 | 58.8 | 13.0 | 69.7 | -8.8 |
| ester C(O)-O | 4.5 | -13.2 | 19.5 | 43.3 | -4.3 | 51.8 | -26.4 |
| thioester C(O)-S | -26.2 | -43.8 | -11.1 | 12.6 | -35.1 | 21.3 | -57.1 |
| siloxane Si-O-Si | 12.1 | 57.3 | -42.3 | 51.3 | 16.3 | 42.5 | 60.5 |
| silazane Si-N-Si | -44.6 | 1.1 | -98.7 | -5.0 | -40.6 | -13.9 | 3.7 |
| disilane Si-Si | -122.5 | -78.3 | -177.2 | -85.7 | -118.7 | -92.2 | -74.3 |
| aminoborane B-N | -14.0 | -7.2 | -34.0 | 46.9 | -11.7 | 49.9 | -8.3 |
| borinate ester B-O | -6.5 | 0.1 | -26.6 | 54.1 | -4.3 | 57.2 | -0.9 |
| sulfonamide SO2-N | 0.9 | -2.6 | 1.9 | 23.8 | -0.3 | 60.2 | -10.6 |
| sulfenamide S-N | 27.1 | -1.4 | 34.3 | -45.8 | 18.2 | -69.4 | -17.7 |
| phosphotriester P-O-C | 0.2 | 10.5 | -17.0 | 48.2 | -4.3 | 61.8 | 13.9 |
| phosphoramidate P-N | -14.4 | -4.3 | -31.6 | 33.0 | -19.1 | 47.2 | -0.8 |
| pyrophosphate P-O-P | -18.9 | -6.0 | -35.4 | 34.3 | -23.1 | 43.1 | -5.1 |
| ether C-O-C | 6.6 | -8.6 | -0.3 | -26.6 | -4.3 | -98.7 | -30.0 |
| amine C-N-C | 18.4 | 2.8 | 11.4 | -15.7 | 7.4 | -86.9 | -18.2 |
| imine C=N | -1.0 | 14.1 | -8.8 | 33.5 | 10.5 | -45.4 | -33.4 |
| amidine | -47.9 | 4.4 | - | -12.6 | 11.6 | - | -12.4 |
| phosphazene P=N | -131.0 | -14.4 | - | -92.0 | - | - | 11.3 |

Solvent conditions: H2O 298.15 K eps 78.4 Pvap 0.0317 bar; NH3 240 K eps 22.4 1.03 bar; HF 273.15 K eps 84 0.48 bar; H2S 200 K eps 9.3 0.51 bar; MeOH 298.15 K eps 32.7 0.169 bar; HCN 280 K eps 115 0.51 bar; N2H4 298.15 K eps 51.7 0.0192 bar. Method: B3LYP-D3BJ/def2-TZVP//GFN2 + IEF-PCM (SVP cavity); gas 126 files, PCM 310 files, TZVP-PCM 94 of 224 planned (paused). Reaction scheme (reactions.py): link + H-Z -> Z-prefix + leaving group, with special product sets for imine/amidine/phosphazene; model compounds e.g. amide CC(=O)NC, aminoborane CB(C)NC, phosphoramidate COP(=O)(OC)NC, phosphazene COP(OC)(OC)=NC. Verdict: HCN and H2S are the most benign protic media, hydrazine, HF, water and MeOH are hostile to B-N, P-N, P-O-P and P=N; caveat: neutral species only (ionised products in HCN/NH3 not computed), and the ws2 table above for H2SO4/HF/H2S/HCN/formamide/N2H4 uses a partly different model set (values differ by up to ~15 kJ/mol for P-N).

## 3. Folding screen

### 3.0 THE POTENTIAL FAILS ITS POSITIVE CONTROL (C8, 22 Dec, decisive)

**Step 1 verdict: MELTS.** 3 of 3 full 500-ps unbiased runs of the mPE 12-mer helix in GFN-FF with ALPB acetonitrile at 298 K unfolded: 0.0 / 0.7 / 1.4 of 6 helix contacts over the last 100 ps, 0 per cent folded across the last 250 ps. A 4th run stopped at 43 ps on a bond check. **GFN-FF/ALPB will not hold the one structure known experimentally to fold, so it cannot be trusted to fold anything.**

**Scope: this undercuts EVERY fold verdict built on GFN-FF minima, not only mPE.** The -55 kJ/mol helix advantage reported earlier is a property of single minima, which survive only because nothing is allowed to move; it vanishes once the structure is free to evolve. The gdiag8 numbers (GFN-FF -55, GFN2 -42, with mRRHO -29 / -18) therefore describe minima, not a folded state.

**Solvent cross-check: no verdict.** Over 1,234 saved frames the acetonitrile-against-chloroform free-energy difference came out +16 or +2 kJ/mol depending on estimator, and independent runs disagreed in sign. Whether ALPB gets the solvent trend backwards is still open, neither confirmed nor cleared.

**C8 stopped at the pre-set gate and did NOT start the 36-hour two-solvent run**, since the model already fails the simpler test. Correct under the gate as written.

**What remains.** Explicit solvent (C8 PLAN_MD.md gates 0-1, about 3 days on its hardware) is the only route left to a trustworthy folding answer for this chemistry. C8 flags it as the user's decision, not one to start unasked. Nothing running; C8 pushed 4c81cef.


⚠️ INVALID: every folding verdict in this section (fold diversity, pairD, CLEAR- labels) is void because the positive control (mPE 12-mer) failed; see section 9.

**Older foldscreen (main, foldscreen/FINDINGS.md 3962ab08):** basin hopping, GFN-FF + ALPB, 18 backbones, stage A in acetonitrile. No reproducible sequence signal: replicate Jaccard about 0.46 vs unrelated 0.42 at NBH = 60; at NBH = 150 0.54 vs 0.57; L = 8: same 0.43, different 0.45; L = 12: 0.48 vs 0.40; L = 20: 0.35 vs 0.34. CS2/ALPB was unphysical and dropped. H2S/SO2 stand-in numbers in section 2.3.

**Current pipeline (ws1-fold fold2 75f07d0f, 12-15 23:12; ws8-fold-b 83aa68af and HANDOFF_C8 be188e7b):** `pipe2.py`: GFN-FF/ALPB metadynamics at 300 K, dt 1.0 fs, H mass 4, 50 ps pieces (25 ps in control); kpush = f * 1e-3 * Nat Eh, f in {3, 1.5, 0.75}, alpha in {1.3, 0.78}; up to 120 snapshot optimisations per piece; CREGEN 10 kcal/mol window; top-20 RRHO at 240 K; 450 ps per L = 12 run; 4 random "apbs" sequences x 2 replicates. Signal = same-sequence minus different-sequence ensemble similarity (weighted Jaccard, 240 K Boltzmann); CLEAR+ > 0.15, CLEAR- < 0.05; needs 4 sequences x 2 replicates. Rule: a run failing after >= 60% of time is finalised short; otherwise one retry, then missing. Weightings: E, G (E + RRHO 240 K), U (unweighted).

**Results (recomputed with `analyze.py 240 res2`, merged ws1 + ws8, 59 result files; signal E / G / U):**

| family | solvent | nseq | nrun | E | G | U | verdict |
|---|---|---|---|---|---|---|---|
| aminoborane | acetone | 4 | 8 | -0.04 | -0.02 | +0.03 | CLEAR- ⚠️ UNRELIABLE |
| aminoborane | acetonitrile | 4 | 8 | -0.04 | +0.01 | +0.03 | CLEAR- ⚠️ UNRELIABLE |
| aminoborane | ch2cl2 | 4 | 7 | -0.02 | -0.01 | +0.06 | no verdict (4th sequence missing) |
| aminoborane | hexane | 3 | 6 | -0.01 | +0.02 | +0.03 | no verdict |
| mixPA_BN_one | acetone | 4 | 8 | +0.08 | +0.04 | +0.01 | ambiguous under E, CLEAR- ⚠️ UNRELIABLE under G/U |
| mixPA_BN_one | acetonitrile | 4 | 8 | +0.03 | +0.02 | -0.04 | CLEAR- ⚠️ UNRELIABLE |
| mixPA_BN_one | ch2cl2 | 3 | 6 | -0.10 | +0.05 | +0.04 | no verdict |
| mixPA_BN_one | hexane | 4 | 8 | -0.09 | -0.09 | +0.02 | CLEAR- ⚠️ UNRELIABLE (newly computed by me, not in the files) |

Thiazyl_phos, phosphoramidate and peptide control were not started. The aminoborane ch2cl2 4th sequence apsbbbpbbspa_r0 is missing.

⚠️ INVALID: **Positive control failure (mPE 12-mer, 2-methoxyethyl esters, 302 atoms, acetonitrile, 4 replicates, pipe2 settings, GAS_FALLBACK = True):** all replicates died at 75-225 ps (r0 175, r1 50, r2 100, r3 225 ps) as atoms detached ("no bond partners for atom 89") and the topology broke; ALPB optimisations initially failed to converge ("internal rational function error"), fixed with a gas-phase pre-opt fallback. i/i+6 contacts in the lowest-E conformer: 2, 1, 2, 1 (full helix = 6); replicate similarity 0.00-0.08 (r0-r3 0.53). So every L = 12 CLEAR- means "not detectable with this sampler", not "does not fold".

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

1. C6: finish PA1, BN2, PN1 shuttle barriers and the NH4 extensions in NH3; compare with the 103-120 kJ/mol decay floor (SA1 252 and PA1 200 are single paths, so neither link has passed yet; the NH4+ routes and a path check on SA1 decide it). Also add B3LYP correction 10-20 kJ/mol.
2. C9: finish the DFT TS stage in S8 (B1, B3-B9), lead MD with P1 letters, redo ionic-amine ion pair sampling with MD; decide if P(III) letters can coexist with S8.
3. C2: resolve P-N HF shuttle (invalid 198 kJ/mol), finish H2SO4 SVP re-opt (8 of 10 species left) and rerun the protonation calibration; run ext.py (trace-water hydrolysis).
4. C8: ctrl8 with FRAME_CHECK; if the control still fails, no folding verdict can be trusted; then L = 12 re-screen and L = 20.
5. C7: finish the 70-job queue (Al2Me6 dimerisation changes AlMe3 letters), settle the C2H6 184 K strict-window gap, check residual imaginary modes.
6. C5: more engineered backbones with measured or calibrated l12 (dimers); pin kij/l12 for CO2-CH4/C2H6 and N2.
7. C3/C10: Fe(II) and Cu(II) geometries, carrier letters, SO2 Ca/Mg and H2S Ca VOID cases, 130 kJ/mol bare-vs-cluster gap for SO2 acetate on Cu.
8. C4: IM2/PP3/SS1 barriers for energy currency in NH3 and CO2.
9. Release of whole-template product (temperature cycle fails; scaling 0.73) and water-poor NH3 world (assumption_review_2 A1).
10. Main hygiene: merge branch results (RESULTS.md on main is stale: older E_coh fit, 3-polymer rms 1.4); the K2S5 melt used GFN1 for all three jobs (one failed).

11. (second pass) Compute DFT recheck of the nonhb SO2 and top-5 contact pairs; compute Cu(II)/Cu(I)-thiolate redox directly (Cu(II)(NH3)4 + MeS- -> Cu(I) + 1/2 MeSSMe); unify the P-N model between ws2 and solvolysis; run H2O/MeOH/HCN barriers for B-N and P-N (thermodynamics alone says they hydrolyse); run IM2/PP3/SS1 barriers; build a rigid end-on stereo reader or drop polytype reading.
12. (second pass) Priorities that moved: warm pressurised NH3 and wet-dry NH3 stay first; HCN/H2S solvolysis result makes H2S more attractive for link survival; polytype/lattice heredity needs low-melting inorganic solvents (section 2.7); folding must restart from a passing control.

---

## 6. Earlier workstreams

Sources are main-branch files at 3962ab08 (14 Dec 14:38) unless stated. Codes (A1-A6, PA1, BN2, PN1, SA1, IM2, PP3, SS1, mixPA_BN_one) are defined in section 8.

### 6.1 Non-H-bond recognition (nova/nonhb, nova/titan, nova/codes/hbond.py; 3962ab08)

**Question.** Can letters recognise each other by contacts other than H bonds (pi-acceptor/donor, sigma-hole, dative, shape)?
**Method.** GFN2-xTB, ALPB hexane and CS2 stand-ins (CS2 unphysical, see section 9), 10 random docking starts per pair (12 for Titan shape letters), contact exchange w_AB = E_AB + E_SS - E_AS - E_BS with S = ethane, kJ/mol. The same w is used at 94/200/300 K; only the error exp(-gap/RT) changes.
**Results (hexane).** TCNE+NMe3 -47.5, TCNE+pyridine -42.3, thiadiazole+TCNE -20.2, PCl3+triazine -19.6, triazine+TCNE -19.0, thiadiazole+PCl3 -18.3, C6F6+NMe3 -14.7, C6F6+pyridine -14.6, C6F6+thiadiazole -13.1. Best partners with gap and error at 94 K: BrCN->SO2 -18.6 (gap 4.7, 2.3e-3); PCl3->triazine -19.6 (1.3, 0.20); TCNE->NMe3 -47.5 (5.2, 1.3e-3); benzene->SO2 -13.8 (2.0, 7.5e-2); thiophene->TCNE -16.5 (1.5, 0.15); C6F6->NMe3 -14.7 (0.1, 0.83). CS2 values similar (TCNE+NMe3 -46.2, PCl3+triazine -19.5). Hunter H-bond code screen: best contacts (kJ/mol) water -8.2, NH3 -10.8, H2S -22.7, SO2 -13.2, CO2 -19.2, S8 -23.8, ethane -41.0, methane -40.0, N2 -38.3, toluene -28.2, benzene -28.7, CS2 -37.0; HF and H2SO4 none.
**Verdict.** One donor/acceptor axis gives a binary code per contact; multi-letter alphabets need patterns of sites on one face. Apolar shape letters are weak except cyanoacetylene self-pairing (section 2.12).
**Caveats.** ⚠️ UNRELIABLE: SO2 rows (SO2 dimer -128.2, NMe3.SO2 -84.9 vs ~-40 experimental) are an xTB artefact, excluded pending DFT. ⚠️ UNRELIABLE: NH3 beta_S = 6.5 is inferred; Hunter errors of 1e-12 to 1e-69 are artefacts (assumption_review.md section 3.2: product inhibition and wobble mismatches keep partial contacts; errors 1e2-1e4x too small). ⚠️ UNRELIABLE: cyclohexane +20 kJ/mol entries.
**Open.** DFT recheck of SO2 and of the top 5 pairs; rigid-frame stereo letters.
**Files.** nova/nonhb/analysis.txt, nonhb_letters.py; nova/titan/shape_letters.json; nova/codes/hbond.py, hbond.json, hbond_abiotic.json (all 3962ab08).

### 6.2 Code reading by Lewis (dative) pairs (nova/codes/dative.py, NOTES_dative.md, dative_analysis.json; 3962ab08; ws7-cold nova/cold/dative_bulky.py)

**Question.** Can dative B/Al/Ga-N/P/O/S links act as letters or links in non-H-bond solvents?
**Method.** Gas dG298 with B3LYP-D3BJ, PBE0, M06-2X, DF-MP2 (with and without counterpoise), versus Brown experimental adduct data; solvent competition by PCM (apolar eps 2.4, NH3 22.4, SO2 15.0, CO2 1.6; 298/240/250/260 K).
**Results (gas dG298, kJ/mol).** BMe3.NMe3 exp -16.6 vs B3LYP +14.7, PBE0 +0.6, M06-2X -10.2; BMe3.NH3 -7.8 vs +2.9/-12.5/-9.5; BMe3.py -15.0 vs +6.4/-7.4; BMe3.PMe3 -17.9 vs -10.9/-27.3/-10.2; AlMe3.NMe3 B3LYP -54.8, M06-2X -70.5, MP2 -73.6. Mean signed error B3LYP +17.6, PBE0 +2.7, M06-2X +4.1 (SD ~5, reference method), DF-MP2 without CP -14.7 (overbinds). Solvent effects (dG_eff vs gas): apolar BMe3.NMe3 +0.6, BMe3.PMe3 -24.3, AlMe3.NMe3 -63.7; NH3: BMe3.NH3 -31.1, AlMe3.NH3 -79.9, BMe3.NMe3 +23.1, AlMe3.NMe3 +14.0. Steric code pyridine/2,6-lutidine ~77 kJ/mol (lutidine adduct +71 apolar), +-20. Cold-liquid link floors (C7): 94 K 46.3/21.2/53.3, ddG_min 9.1; 111 K 55.1/25.4/63.5, ddG_min 10.8 (section 2.10).
**Verdict.** B3LYP underbinds dative bonds by ~20 kJ/mol; M06-2X or CP-MP2 needed. Dative codes need an apolar or weakly basic solvent; NH3 kills them.
**Caveats.** ⚠️ UNRELIABLE: B3LYP-D3BJ dative values (superseded by M06-2X/CP-MP2). ⚠️ INVALID: early dative.py 1 atm -> 1 M standard-state conversion had a sign error (fixed; any dative number from before the fix is unreliable, section 9). Species: section 8.
**Open.** 70-job C7 queue (Al2Me6 dimerisation changes AlMe3 letters); C2H6 184 K strict window has no hit.

### 6.3 Heredity without pairing (nova/heredity/FINDINGS.md, DESIGN.md; 3962ab08)

**Question.** Can information be copied without base pairing?
**Method.** (Sim 1) whole-face stacking with real xTB blocks (TCNE, pyridine, thiadiazole, triazine, benzene) at 94-300 K; (Sim 2) copy_model with codeword letters; (Sim 3) pattern_copy.py Monte-Carlo of cation patterns in frustrated lattices.
**Results.** Sim 1: zero heritable types at 94-300 K (stickiness); ideal matrices <= 16 types (k = 4, n = 3); stickiness >= 5 kJ/mol at 200 K destroys; D ~ 7-8 RT at 94/200/300 K (6, 12, 16 kJ/mol); read length ~3 sites (3-4 bits). Sim 2: D 0.5 RT gives code (2,8,8) error 1.8e-2, ~125 bits; 1 RT 3.4e-4, ~6,700 bits; 2 RT 1.1e-7, ~2e7 bits (cap-limited); 4-8 RT with dT/T >= 0.5 3.9e-11, ~6e10 bits; like-with-like pairing = complementary; stickiness <= 1 RT harmless; release needs >= 10% temperature swing (5% -> <= 13 bits) or chemical release. Sim 3: Jh = 0, Jv >= 3-4 RT gives ~1 bit/site, fidelity 0.997-1.000; square Jh = 4 <= 0.02 bits/site; triangular Jh = 4, Jv = 6 0.29 bits/site (0.34 with 300 sweeps, L = 64, 3 seeds; square 0.07), Wannier capacity 0.323 k = 0.47 bits/site. Needs T_growth < T_c/7 (chalcopyrite <~120 K, pyrrhotite <~85 K, albite <~140 K, dolomite <~200 K; approximate [M], ⚠️ UNRELIABLE) and Ea_bulk >~ 47 RT: oxides 650-1000 K, sulfides 400-650 K, halides 250-380 K, hence low-melting inorganic solvents (section 2.7).
**Verdict.** Heredity works only with positional mapping and cyclic release; vertical templating alone gives limited heredity.
**Caveats.** Model-level (lattice and matrix), not first-principles for the chemistry; the stickiness numbers come from xTB contact energies (GFN2).

### 6.4 Inorganic genes and polytypes (nova/inorganic/FINDINGS_polytype.md, READOUT_NOTES.md, tactic_bh.py; 3962ab08)

**Question.** Can a crystal stacking sequence (polytype) be the gene, copied by screw-dislocation growth?
**Method.** Solid-on-solid Monte Carlo, 323 runs, L = 40, 20 layers, 2 seeds; stereo reader by MMFF94 + basin hopping, 3 seeds; 1D tight-binding SiC band model for phenotype.
**Results.** Screw-dislocated crystals copy >= 0.99/layer in a window whose top edge is ~J^2 (about 0.5, 1.2, >= 1.4-2 kT for J = 3, 4, 5); flat crystal 0.5; real J ~10-30 kT (0.3-0.9 J/m2 x (0.3-0.38 nm)^2), so real crystals are deep inside the window; eps >= 1 kT per h-atom erases the gene, 0.5 kT is fine; recombination by dislocation merging. Stereo reader: flexible 0.78 bits of 2 (0.81 at 94 K) ⚠️ INVALID (nitriles sideways, angle 60-75 deg; end-on at every layer costs ~90 kJ/mol); realistic end-on reader (units 0,2,4 coordinated, angle restraint ~16 kcal/mol/rad2 outside 165-180 deg, strain ~17 kJ/mol) reads 0.03-0.05 bits of 3; every template selects syndiotactic rrrr by 2-5 kJ/mol. Phenotype: tight-binding (onsite h +1.98 eV, h-h -1.07 eV, hopping 1.82 eV from m_par 0.33) fits 8 SiC gaps to 40 meV rms; 4H-SiC Shockley fault predicted 0.46 eV well, ~2.80 eV vs observed 2.9-2.95 eV; 2,538 genotypes (b = 1-14), 11.3 bits stored, 64 distinct gaps at b = 14, 5.4 bits expressed; every star (3000-7000 K) selects plain 3C (zero information).
**Verdict.** Best storage and copying found, nearly mute phenotype; the information cannot be read into a molecular product by stereo reading.
**Open.** A reader that works end-on; any phenotype beyond band gap.

### 6.5 Translation with metal-ion readers (nova/translation, nova/inorganic readout; ws3 readout2, ws10 readout2b; 3962ab08, 6580cd48, eae23010)

**Question.** Can a metal-ion template read a strand (letters on a strand bind a metal; metal-bridged adaptor places the next unit)?
**Method.** M06-2X/def2-TZVP + PCM on GFN2/ALPB geometries, RRHO 240 K, ligands exchanged one NH3 at a time (NH3 table in section 2.1), then a kinetic processive-reader model (template_fidelity, release_check).
**Results.** Section 2.1 table (Mg acetate -47, MeS- +38 oi; Cu MeS- -52; Al acetate -101; Zn MeS- -74; Ca acetate -63) plus ddG vs Mg: Al -54/-102/-2/-32/0/-28/-43/+17 (acetate, MeS-, imid, HS-, MeNH2, CN-, Cl-, H2O), Zn +2/-111/+7/-47/+1/-20/-47/+31, Cu +42/-90/+3/-27/-2/-29/-26/+31, Ca -16/-77/+7/-31/+2/-3/-30/+14, Na +47/-51/+4/+22/-2/+101/-33/-20. Mutual information 1.46 of 2.58 bits. Processive reader (10 mM, 100-mer): Cu/Mg k_link 1e-6: error 2.3e-11, 6.3 yr; 1e-3: 4.1e-10, 3.1 yr; 1: 3.9e-7, 3.1 yr; 1e3: 3.9e-4; 270 K 8.7/7.6 d (errors 4.2e-10/9.9e-8); 300 K 1.3 d/3.4 h (2.7e-9/3.5e-8); release S-site/O-site 4.85 h/22.5 d (240 K), 5.2 min/3.5 h (270 K), 12.4 s/3.8 min (300 K). Ideal window 240 K: right letter -50.3 to -20.7, wrong >= 18.4 weaker (300 K -62.8 to -25.8, >= 23.0). Tether rebinding: k_tr = 1e6 3.1 yr; 1e3 4.3-15.2 yr; 1 s-1 1.2e3-1.2e4 yr; needs a ratchet. Architecture: covalent S/O strand, ions loaded from solution, S-Cu-S/O-Mg-O bridges, two-head adaptor reads a 2-site codon (4 codons).
**Verdict.** Cu/Mg works on paper; Al, Zn, Ca fail; release of a finished product fails thermally (section 2.1).
**Caveats.** ⚠️ UNRELIABLE: guessed/water-scaled exchange rates (section 2.1); ⚠️ INVALID: Cu(II)-MeS- +110 kJ/mol (C:Cu2:MeS-, donor-M distance 4.33 Å, thiolate left the metal; transcript only, the repo JSON nova/inorganic/readout/C_Cu2_MeS-.json carries the geometry; rule since then: flag any readout with donor-M distance > 3 Å as UNBOUND, never as a dG); ws3 Fe UKS run unfinished (Fe rows flagged i); MeS- + H2S pKa 10.3 vs 7 (⚠️ SUPERSEDED in ws10).

### 6.6 Ligand-field redox lock (nova/ligandfield/NOTES.md, redox_lock.out; 3962ab08)

**Question.** Can a redox-gated lability (inert M(III), labile M(II)) lock letters in place?
**Method.** Marcus rate matching and lability contrast from aqueous potentials taken from memory (⚠️ UNRELIABLE, not computed).
**Results.** Redox alone gives a nested code, not one-to-one; Marcus matching needs lambda <= 0.5 eV and letters >= 0.6 V apart (error 3.3e-4 at lambda 0.5, dE 0.6; 8.6e-3 at lambda 0.8); lability contrast Cr2+/Cr3+ 4.2e14 = 33.7 RT, Co(II)/Co(III) ammine 3.0e12 = 28.7 RT, Fe2+/Fe3+ 2.5e4 = 10.1 RT (13.8 RT needed; assumption_review_2 gives 31.5/27.9/10.2/8.5 for Cr/Co/Fe/Ru). Realistic alphabet binary (Cr -0.41 V, Co-ammine +0.10 V).
**Open.** Site preference Cr(II) vs Co(II), N- vs S-thiocyanate by angular overlap (not done).

### 6.7 Foldscreen (nova/foldscreen; ws1-fold, ws8-fold-b; main 3962ab08)

**Question.** Does a backbone fold into sequence-dependent shapes (needed for catalysis)?
**Method.** GFN-FF + ALPB basin hopping then metadynamics pipe2; letters a/p/b/s; families and mixed masks (section 3 and registry).
**Results.** Stage-A scores, mixed-backbone balance (mixPA_BN_one: gap 48.1, 6/6 distinct, pairD 0.58, 2.8 sites/seq, 16 geometries in CH2Cl2); mixPA_BN_caps falsified (gap 101, 3 distinct, pairD 0.31); aminoalane weak (gap 4.4, pop300 0.46; maybe GFN-FF artefact); Zn-ion gaps 970 kJ/mol are metal-placement gaps; peptide in H2S gap 6.0. Convergence tests of 13-14 Dec: NBH = 60 replicate Jaccard 0.46 vs unrelated 0.42; NBH = 150 0.54 vs 0.57; L = 8 ens same 0.43 vs different 0.45; L = 12 0.48 vs 0.40; L = 20 0.35 vs 0.34; variants 0.51-0.52.
**Verdict.** ⚠️ INVALID: all fold-diversity, pairD and robustness claims (replicates are as similar as unrelated sequences; positive control mPE fails, section 3). ⚠️ INVALID: CS2/ALPB runs; torn-off-atom urea/phosphonate rankings; aminoborane/CS2 560 kJ/mol gap (stale xtbopt).
**Open.** site_md not run; pieces2 smoke-tested only (four 2-mers gather around Zn(NH3)2; separate pieces favoured by missing translational entropy, RT ln(1 M/c) ~ 17 kJ/mol at 1 mM, 300 K).

### 6.8 Solvent screening and ranking (nova/screen; 3962ab08)

**Question.** Which solvents satisfy the copy-cycle window, solubility and link survival?
**Method.** Temperature-scaled windows RT ln(kT/h t); regular-solution estimates; reviews by sub-agents.
**Results.** Windows (copy <= 1 day / discrimination RT / storage gap 13.8 RT in kJ/mol): 77 K 25/4.4/8.8; 94 K 31/5.4/10.8; 150 K 50/8.6/17.2; 200 K 67/11.5/22.9; 240 K 81/13.8/27.5; 300 K 102/17.2/34.4; 400 K 137/22.9/45.9; 700 K 243/40.2/80.3; 1000 K 349/57.4/114.7; 1500 K 529/86.0/172.1. Ranking (solvent_rerank_2.md, 9 Dec 20:30) in section 2.15/2.19: 1 warm pressurised water-poor NH3 280-330 K 6-20 bar; 2 NH3 + hydrocarbon wet-dry interface; 3 formamide 276-483 K; 4 chloride/chloroaluminate/polysulfide fluxes as gene medium; 5 nitrile phase; 6 liquid/sc CO2; 7 redox-locked metal sequences in thiocyanate melts or NH3-NH4SCN; 8 warm alkanes; 9 SO2; 10 silicate/carbonate melts (storage only); 11 H2SO4; 12 Titan 94 K; 13 H2S/liquid S; 14 fluoride melts/HF. Polarity is not required; H bonds are nothing special. Review (assumption_review.md, 18 rows): relative kinetic rule, concentration penalty +44 kJ/mol (298 K) / +35 (NH3 240 K) exceeds the barrier gap, product inhibition, habitat lifetime.
**Caveats.** ⚠️ SUPERSEDED: inorganic_and_unusual.md absolute-bar verdicts (reopened by the relative rule); ⚠️ UNRELIABLE: physics.py values from memory.

### 6.9 Cell models (nova/cellmodels; f316feb5, copycycle a4e1ddf7)

**Question.** Do the cell-level requirements (copy cycle, constancy, RAF, evolvability) close?
**Results.** Section 1.1 windows; A4 constancy (a/p/b/s set worst swap: N2 23 RT, CH4 19, C2H6 12, CO2 8, NH3 18, S8 9; fix sets NH3 {PMe3/Me2Se, NMe3, Me2O, tBu} 2.3 RT, round 2 {Me2S, MeOtBu, cyclopentyl, Me2NEt} 0.3 RT (-8.7, -8.3, -8.2, -8.9 kJ/mol; realistic 1-2 RT given SMD error 2-4)); A3 RAF self-sustaining once ~1.1-1.9 catalysed reactions per molecule (random function ~1e-11, Keefe and Szostak); network scenarios S1 8 proteins/6 essential 1,040/1,680/3,280 letters (60/100/200-residue proteins), S2 12/8 1,520/2,480/4,880, S3 18/14 2,320/3,760/7,360, S4 79/55 9,640/15,960/31,760; translation reader needs 10-12 kJ/mol vs 21-26 for copying; chirality: phosphoramidate stereogenic, B-N/sulfamide/symmetric phosphazene achiral, selectivity 18-28 kJ/mol; adapt.py 300-5,700 generations: NH3 240 K ligation <= 59-74, decay >= 103-118; proofreading halves ddG (22-26 -> 11-13) raising drive 32-40 -> 48-58. CELL_GUIDELINES.md rules A1-A12.
**Caveats.** ⚠️ SUPERSEDED: early E_coh fit 0.362 E_int + 23.5, rms-1.4 3-polymer check, CO2-derived l12 0.16 (section 1.2/1.4); ⚠️ RETRACTED: "S8 hopeless".

### 6.10 Barrier workstreams not covered elsewhere (acn, ws6/ws2/ws9)

See section 2.1 (NH3 barriers), 2.2 (HF), 2.6 (S8). Sulfur-ring reference reactions (ws9 sref.py): GFN2 + ALPB(CS2) at 400/500 K, DFT B3LYP-D3BJ/TZVP//GFN2; GFN2 phosphazene metathesis +54.6/+49.3 vs DFT -33.5/-38.8 kJ/mol (⚠️ SUPERSEDED, wrong sign).

---

## 7. Literature comparison

**Source.** The user's literature synthesis (life-requirements-analysis.md, uploaded 13 Dec; transcript only) and nova/lit/MIT_solvents.md, nova/CELL_GUIDELINES.md (3962ab08).

| theme | literature position | what Nova computed | gap/status |
|---|---|---|---|
| disequilibrium | Benner 2017, Bartlett and Wong 2020, England 2013, McKay 2014: life needs a free-energy gradient; England bound beta<Q> >= 2 n ln(n tau_hyd/tau_div) - dS (RNA ~7, DNA ~16, reaction ~10 kcal/mol) | currency IM2 -50.4, PP3 -29.5, SS1 -26.4 kJ/mol; A8 floor 10-30 kJ/mol/link | barriers for currency not run |
| fluid medium | Bains 2004: rate ~ T/eta; liquid N2 ~0.35, liquid CH4 ~0.76 of water | cold liquids only for dative/apolar designs, copy windows 8.8-30 kJ/mol | solubility fails for most backbones |
| RAF/ACN | Hordijk and Steel 2018: RAF at ~1-2 catalysed reactions per molecule; Blokhuis, Lacoste and Nghe 2020 | A3 raf 1.1-1.9; acn g4h9 network 47 amidine-carried cores, barriers 129-151 kJ/mol | cold NH3 too slow, warm needed |
| heritable constancy | Benner polyelectrolyte theory; Hoshika 2019 hachimoji; Arangundy-Franklin 2019 uncharged backbone (Sp only; Km up to 100x worse); Petkowski/Seager PNA in H2SO4 (< 28.6% degraded in >= 14 d) | A4 constancy 0.2-2.3 RT after fixes; non-H-bond codes binary | no multi-letter non-H-bond code |
| error threshold | Szathmary 2006, Jeancolas 2020: relaxed ~7000-8000 nt at q = 0.999 | sim 2 codes 1e-11 error | |
| robustness | Wagner 2008 | A7 24-mutant scan (planned, not in repo) | |
| four controls | Ruiz-Mirazo 2017 | CELL_GUIDELINES A1-A12 | compartment A9 not simulated |
| MIT solvent argument | Bains/Petkowski/Seager 2024 (arXiv:2401.07296): only protonating solvents fulfil all requirements; liquid CO2 the non-protonating exception; H2SO4 kinetics DB (Life 11:400 2021: 286 studies, 130 groups); amino acids stable in D2SO4 (Astrobiology 24:386); nucleobases 1 yr stable (Life 14:538); Life 10:84 silicon in NH3 aggressive ammonolysis, "not studied"; cryosolvent solubility ppt-ppm | NH3 solvolysis column (section 2.1); cold solubility fails for polar, passes for A5/A2/A3 | ⚠️ their per-solvent verdicts for NH3/H2S/SO2/HF NOT verified (PDF unreadable); Bains 2004 not fully read |

Gaps the user's document named and Nova's position: no worked non-aqueous genetic polymer with function (Nova: none yet); energy currencies hand-waved (Nova: computed thermodynamics, no barriers); compartment unresolved (Nova: not simulated). The user's request to compare against Non-Aqueous Astrobiology (Bains, Petkowski, Seager) on 11 Dec was not answered in the transcript (usage limit message). The assistant's 14 Dec answer (transcript only): covered by running jobs A1, A5, part of A6, the MIT argument; partly A2 (solubility/density, no diffusion) and A7; not worked on then A3, A4, rest of A6, A8-A12 (A3, A4, A6, A8 then became cellmodels).

---

## 8. Molecule registry

Columns as requested. Formulas are computed with RDKit from the SMILES shown; polymer repeat units use * and R = side group. "structure not found in files" means no SMILES or coordinates were located. Foldscreen families are built by `foldscreen.build(fam, seq)` (letters a isobutyl, p cyanomethyl, b 4-methylimidazol-4-yl-methyl, s mercaptomethyl). A5 "nBu-phosphazene" is *-[N=P(CH2CH2CH2CH3)(R)]-* with R = CH2SMe, CH2CN, 2-furyl, isobutyl in the 4-mer. Metal and melt entries have no SMILES; ws0 melt boxes are MD boxes of ions. Formamide/other solvents are given as the neat molecule.

| code | name | formula | SMILES | structure | source |
|---|---|---|---|---|---|
| A1 | siloxane 4-mer (apolar backbone, cold-liquid screen) | C18H37NO5SSi4 | C[Si](C)(CSC)O[Si](C)(CC#N)O[Si](C)(c1ccco1)O[Si](C)(CC(C)C)OC | *[Si](C)(R)O* : [Si](CH3)(R)-O repeat; 4 residues R = CH2SMe, CH2CN, 2-furyl, isobutyl; CH3 end caps; methyl-capped 4-mer | ws5-cryo nova/cryo5/common.py APOLAR |
| A2 | carbosilane 4-mer (apolar backbone, cold-liquid screen) | C22H45NOSSi4 | C[Si](C)(CSC)C[Si](C)(CC#N)C[Si](C)(c1ccco1)C[Si](C)(CC(C)C)CC | [Si](CH3)(R)-CH2 repeat; methyl-capped 4-mer | ws5-cryo nova/cryo5/common.py APOLAR |
| A3 | polysilane 4-mer (apolar backbone, cold-liquid screen) | C18H37NOSSi4 | C[Si](C)(CSC)[Si](C)(CC#N)[Si](C)(c1ccco1)[Si](C)(CC(C)C)C | [Si](CH3)(R) repeat, Si-Si bonded; methyl-capped 4-mer | ws5-cryo nova/cryo5/common.py APOLAR |
| A4 | vinyl polymer 4-mer (apolar backbone, cold-liquid screen) | C22H37NOS | CCC(CSC)CC(CC#N)CC(c1ccco1)CC(CC(C)C)C | CH2-CH(R) repeat; methyl-capped 4-mer | ws5-cryo nova/cryo5/common.py APOLAR |
| A5 | n-butyl phosphazene 4-mer (apolar backbone, cold-liquid screen) | C30H61N5OP4S | CP(CCCC)(CSC)=NP(CCCC)(CC#N)=NP(CCCC)(c1ccco1)=NP(CCCC)(CC(C)C)=NC | [N=P(nBu)(R)] repeat, i.e. *-[N=P(CH2CH2CH2CH3)(R)]-*; methyl-capped 4-mer | ws5-cryo nova/cryo5/common.py APOLAR |
| A6 | phosphinoborane (ionic-drawn) 4-mer (apolar backbone, cold-liquid screen) | C18H45B4NOP4S | C[P+](C)(CSC)[BH2-][P+](C)(CC#N)[BH2-][P+](C)(c1ccco1)[BH2-][P+](C)(CC(C)C)[BH2-]C | [P+](CH3)(R)-[BH2-] repeat; methyl-capped 4-mer | ws5-cryo nova/cryo5/common.py APOLAR |
| A5 repeat | A5 repeat unit | C4H9NP + R | *N=P(CCCC)(R)* | N=P(nBu)(R) unit, R generic shown as CH3 here | derived from common.py APOLAR |
| mono:peptide | peptide monomer unit with end caps (letter a = isobutyl) | C8H17NO | CNC(CC(C)C)C(C)=O | one residue, letter a | ws1/ws5 nova/foldscreen/foldscreen.py FAM + build() |
| tet:peptide | peptide tetramer, letters a p b s (isobutyl, cyanomethyl, 4-methylimidazolyl, mercaptomethyl) | C21H33N7O4S | CNC(CC(C)C)C(=O)NC(CC#N)C(=O)NC(Cc1c[nH]cn1)C(=O)NC(CS)C(C)=O | 4 residues apbs, capped | ws1/ws5 foldscreen.py build() |
| mono:aminoborane | aminoborane monomer unit with end caps (letter a = isobutyl) | C6H18BN | C[BH2-][NH+](C)CC(C)C | one residue, letter a | ws1/ws5 nova/foldscreen/foldscreen.py FAM + build() |
| tet:aminoborane | aminoborane tetramer, letters a p b s (isobutyl, cyanomethyl, 4-methylimidazolyl, mercaptomethyl) | C13H37B4N7S | C[BH2-][NH+]([BH2-][NH+]([BH2-][NH+]([BH2-][NH+](C)CC(C)C)CC#N)Cc1c[nH]cn1)CS | 4 residues apbs, capped | ws1/ws5 foldscreen.py build() |
| mono:phosphazene | phosphazene monomer unit with end caps (letter a = isobutyl) | C7H18NP | CN=P(C)(C)CC(C)C | one residue, letter a | ws1/ws5 nova/foldscreen/foldscreen.py FAM + build() |
| tet:phosphazene | phosphazene tetramer, letters a p b s (isobutyl, cyanomethyl, 4-methylimidazolyl, mercaptomethyl) | C17H37N7P4S | CN=P(C)(CC(C)C)N=P(C)(CC#N)N=P(C)(Cc1c[nH]cn1)N=P(C)(C)CS | 4 residues apbs, capped | ws1/ws5 foldscreen.py build() |
| mono:phosphoramidate | phosphoramidate monomer unit with end caps (letter a = isobutyl) | C7H18NO2P | CCOP(=O)(CC(C)C)NC | one residue, letter a | ws1/ws5 nova/foldscreen/foldscreen.py FAM + build() |
| tet:phosphoramidate | phosphoramidate tetramer, letters a p b s (isobutyl, cyanomethyl, 4-methylimidazolyl, mercaptomethyl) | C17H37N7O8P4S | CCOP(=O)(CS)NCOP(=O)(Cc1c[nH]cn1)NCOP(=O)(CC#N)NCOP(=O)(CC(C)C)NC | 4 residues apbs, capped | ws1/ws5 foldscreen.py build() |
| mono:sulfamide | sulfamide monomer unit with end caps (letter a = isobutyl) | C7H18N2O2S | CNS(=O)(=O)NC(C)CC(C)C | one residue, letter a | ws1/ws5 nova/foldscreen/foldscreen.py FAM + build() |
| tet:sulfamide | sulfamide tetramer, letters a p b s (isobutyl, cyanomethyl, 4-methylimidazolyl, mercaptomethyl) | C17H37N11O8S5 | CNS(=O)(=O)NC(CC(C)C)NS(=O)(=O)NC(CC#N)NS(=O)(=O)NC(Cc1c[nH]cn1)NS(=O)(=O)NC(C)CS | 4 residues apbs, capped | ws1/ws5 foldscreen.py build() |
| mono:thiazyl_phos | thiazyl_phos monomer unit with end caps (letter a = isobutyl) | C8H21N2OPS | CN=S(C)(=O)N=P(C)(C)CC(C)C | one residue, letter a | ws1/ws5 nova/foldscreen/foldscreen.py FAM + build() |
| tet:thiazyl_phos | thiazyl_phos tetramer, letters a p b s (isobutyl, cyanomethyl, 4-methylimidazolyl, mercaptomethyl) | C21H49N11O4P4S5 | CN=S(C)(=O)N=P(C)(CC(C)C)N=S(C)(=O)N=P(C)(CC#N)N=S(C)(=O)N=P(C)(Cc1c[nH]cn1)N=S(C)(=O)N=P(C)(C)CS | 4 residues apbs, capped | ws1/ws5 foldscreen.py build() |
| mono:phosphazane_borane | phosphazane_borane monomer unit with end caps (letter a = isobutyl) | C7H22BN2P | C[BH2-][NH2+]P(C)(CC(C)C)=NC | one residue, letter a | ws1/ws5 nova/foldscreen/foldscreen.py FAM + build() |
| tet:phosphazane_borane | phosphazane_borane tetramer, letters a p b s (isobutyl, cyanomethyl, 4-methylimidazolyl, mercaptomethyl) | C17H53B4N11P4S | C[BH2-][NH2+]P(C)(CS)=N[BH2-][NH2+]P(C)(Cc1c[nH]cn1)=N[BH2-][NH2+]P(C)(CC#N)=N[BH2-][NH2+]P(C)(CC(C)C)=NC | 4 residues apbs, capped | ws1/ws5 foldscreen.py build() |
| mono:silazane | silazane monomer unit with end caps (letter a = isobutyl) | C9H25NSi2 | CC(C)C[Si](C)(C)N[Si](C)(C)C | one residue, letter a | ws1/ws5 nova/foldscreen/foldscreen.py FAM + build() |
| tet:silazane | silazane tetramer, letters a p b s (isobutyl, cyanomethyl, 4-methylimidazolyl, mercaptomethyl) | C19H47N7SSi5 | CC(C)C[Si](C)(N[Si](C)(C)C)N[Si](C)(CC#N)N[Si](C)(Cc1c[nH]cn1)N[Si](C)(C)CS | 4 residues apbs, capped | ws1/ws5 foldscreen.py build() |
| mono:siloxane | siloxane monomer unit with end caps (letter a = isobutyl) | C9H24OSi2 | CC(C)C[Si](C)(C)O[Si](C)(C)C | one residue, letter a | ws1/ws5 nova/foldscreen/foldscreen.py FAM + build() |
| tet:siloxane | siloxane tetramer, letters a p b s (isobutyl, cyanomethyl, 4-methylimidazolyl, mercaptomethyl) | C19H43N3O4SSi5 | CC(C)C[Si](C)(O[Si](C)(C)C)O[Si](C)(CC#N)O[Si](C)(Cc1c[nH]cn1)O[Si](C)(C)CS | 4 residues apbs, capped | ws1/ws5 foldscreen.py build() |
| mono:silane | silane monomer unit with end caps (letter a = isobutyl) | C7H18Si | CC(C)C[Si](C)(C)C | one residue, letter a | ws1/ws5 nova/foldscreen/foldscreen.py FAM + build() |
| tet:silane | silane tetramer, letters a p b s (isobutyl, cyanomethyl, 4-methylimidazolyl, mercaptomethyl) | C17H37N3SSi4 | CC(C)C[Si](C)(C)[Si](C)(CC#N)[Si](C)(Cc1c[nH]cn1)[Si](C)(C)CS | 4 residues apbs, capped | ws1/ws5 foldscreen.py build() |
| mono:carbosilane | carbosilane monomer unit with end caps (letter a = isobutyl) | C8H20Si | CC[Si](C)(C)CC(C)C | one residue, letter a | ws1/ws5 nova/foldscreen/foldscreen.py FAM + build() |
| tet:carbosilane | carbosilane tetramer, letters a p b s (isobutyl, cyanomethyl, 4-methylimidazolyl, mercaptomethyl) | C21H45N3SSi4 | CC[Si](C)(CS)C[Si](C)(Cc1c[nH]cn1)C[Si](C)(CC#N)C[Si](C)(C)CC(C)C | 4 residues apbs, capped | ws1/ws5 foldscreen.py build() |
| mono:aminoalane | aminoalane monomer unit with end caps (letter a = isobutyl) | C6H18AlN | [CH3][AlH2-][NH+](C)CC(C)C | one residue, letter a | ws1/ws5 nova/foldscreen/foldscreen.py FAM + build() |
| tet:aminoalane | aminoalane tetramer, letters a p b s (isobutyl, cyanomethyl, 4-methylimidazolyl, mercaptomethyl) | C13H37Al4N7S | [CH3][AlH2-][NH+](CS)[AlH2-][NH+](Cc1c[nH]cn1)[AlH2-][NH+](CC#N)[AlH2-][NH+](C)CC(C)C | 4 residues apbs, capped | ws1/ws5 foldscreen.py build() |
| mono:phosphonate | phosphonate monomer unit with end caps (letter a = isobutyl) | C8H19O3P | CCCOP(=O)(CC(C)C)OC | one residue, letter a | ws1/ws5 nova/foldscreen/foldscreen.py FAM + build() |
| tet:phosphonate | phosphonate tetramer, letters a p b s (isobutyl, cyanomethyl, 4-methylimidazolyl, mercaptomethyl) | C21H41N3O12P4S | CCCOP(=O)(CS)OCCOP(=O)(Cc1c[nH]cn1)OCCOP(=O)(CC#N)OCCOP(=O)(CC(C)C)OC | 4 residues apbs, capped | ws1/ws5 foldscreen.py build() |
| mono:boronate | boronate monomer unit with end caps (letter a = isobutyl) | C8H19BO2 | CCCOB(CC(C)C)OC | one residue, letter a | ws1/ws5 nova/foldscreen/foldscreen.py FAM + build() |
| tet:boronate | boronate tetramer, letters a p b s (isobutyl, cyanomethyl, 4-methylimidazolyl, mercaptomethyl) | C21H41B4N3O8S | CCCOB(CS)OCCOB(Cc1c[nH]cn1)OCCOB(CC#N)OCCOB(CC(C)C)OC | 4 residues apbs, capped | ws1/ws5 foldscreen.py build() |
| mono:borosiloxane | borosiloxane monomer unit with end caps (letter a = isobutyl) | C10H27BO2Si2 | CB(C)O[Si](C)(CC(C)C)O[Si](C)(C)C | one residue, letter a | ws1/ws5 nova/foldscreen/foldscreen.py FAM + build() |
| tet:borosiloxane | borosiloxane tetramer, letters a p b s (isobutyl, cyanomethyl, 4-methylimidazolyl, mercaptomethyl) | C23H55B4N3O8SSi5 | CB(C)O[Si](C)(CS)OB(C)O[Si](C)(Cc1c[nH]cn1)OB(C)O[Si](C)(CC#N)OB(C)O[Si](C)(CC(C)C)O[Si](C)(C)C | 4 residues apbs, capped | ws1/ws5 foldscreen.py build() |
| mono:amidine | amidine monomer unit with end caps (letter a = isobutyl) | C8H18N2 | CNCC(C)=NCC(C)C | one residue, letter a | ws1/ws5 nova/foldscreen/foldscreen.py FAM + build() |
| tet:amidine | amidine tetramer, letters a p b s (isobutyl, cyanomethyl, 4-methylimidazolyl, mercaptomethyl) | C21H37N11S | CNCC(=NCC(C)C)NCC(=NCC#N)NCC(=NCc1c[nH]cn1)NCC(C)=NCS | 4 residues apbs, capped | ws1/ws5 foldscreen.py build() |
| mono:urea | urea monomer unit with end caps (letter a = isobutyl) | C8H18N2O | CNC(CC(C)C)NC(C)=O | one residue, letter a | ws1/ws5 nova/foldscreen/foldscreen.py FAM + build() |
| tet:urea | urea tetramer, letters a p b s (isobutyl, cyanomethyl, 4-methylimidazolyl, mercaptomethyl) | C21H37N11O4S | CNC(CC(C)C)NC(=O)NC(CC#N)NC(=O)NC(Cc1c[nH]cn1)NC(=O)NC(CS)NC(C)=O | 4 residues apbs, capped | ws1/ws5 foldscreen.py build() |
| mono:peptoid | peptoid monomer unit with end caps (letter a = isobutyl) | C8H17NO | CC(=O)CN(C)CC(C)C | one residue, letter a | ws1/ws5 nova/foldscreen/foldscreen.py FAM + build() |
| tet:peptoid | peptoid tetramer, letters a p b s (isobutyl, cyanomethyl, 4-methylimidazolyl, mercaptomethyl) | C21H33N7O4S | CC(=O)CN(CS)C(=O)CN(Cc1c[nH]cn1)C(=O)CN(CC#N)C(=O)CN(C)CC(C)C | 4 residues apbs, capped | ws1/ws5 foldscreen.py build() |
| mono:isocyanide | isocyanide monomer unit with end caps (letter a = isobutyl) | C7H15N | CC(C)=NCC(C)C | one residue, letter a | ws1/ws5 nova/foldscreen/foldscreen.py FAM + build() |
| tet:isocyanide | isocyanide tetramer, letters a p b s (isobutyl, cyanomethyl, 4-methylimidazolyl, mercaptomethyl) | C17H25N7S | CC(=NCC(C)C)C(=NCC#N)C(=NCc1c[nH]cn1)C(C)=NCS | 4 residues apbs, capped | ws1/ws5 foldscreen.py build() |
| mono:germane | germane monomer unit with end caps (letter a = isobutyl) | C7H18Ge | CC(C)[CH2][Ge]([CH3])([CH3])[CH3] | one residue, letter a | ws1/ws5 nova/foldscreen/foldscreen.py FAM + build() |
| tet:germane | germane tetramer, letters a p b s (isobutyl, cyanomethyl, 4-methylimidazolyl, mercaptomethyl) | C17H37Ge4N3S | CC(C)[CH2][Ge]([CH3])([CH3])[Ge]([CH3])([CH2]C#N)[Ge]([CH3])([CH2]c1c[nH]cn1)[Ge]([CH3])([CH3])[CH2]S | 4 residues apbs, capped | ws1/ws5 foldscreen.py build() |
| mono:vinyl | vinyl monomer unit with end caps (letter a = isobutyl) | C8H18 | CCC(C)CC(C)C | one residue, letter a | ws1/ws5 nova/foldscreen/foldscreen.py FAM + build() |
| tet:vinyl | vinyl tetramer, letters a p b s (isobutyl, cyanomethyl, 4-methylimidazolyl, mercaptomethyl) | C21H37N3S | CCC(CC(C)C)CC(CC#N)CC(Cc1c[nH]cn1)CC(C)CS | 4 residues apbs, capped | ws1/ws5 foldscreen.py build() |
| mono:ester | ester monomer unit with end caps (letter a = isobutyl) | C8H16O2 | COC(CC(C)C)C(C)=O | one residue, letter a | ws1/ws5 nova/foldscreen/foldscreen.py FAM + build() |
| tet:ester | ester tetramer, letters a p b s (isobutyl, cyanomethyl, 4-methylimidazolyl, mercaptomethyl) | C21H29N3O8S | COC(CC(C)C)C(=O)OC(CC#N)C(=O)OC(Cc1c[nH]cn1)C(=O)OC(CS)C(C)=O | 4 residues apbs, capped | ws1/ws5 foldscreen.py build() |
| mono:thioether | thioether monomer unit with end caps (letter a = isobutyl) | C8H18S | CCC(CC(C)C)SC | one residue, letter a | ws1/ws5 nova/foldscreen/foldscreen.py FAM + build() |
| tet:thioether | thioether tetramer, letters a p b s (isobutyl, cyanomethyl, 4-methylimidazolyl, mercaptomethyl) | C21H37N3S5 | CCC(CS)SCC(Cc1c[nH]cn1)SCC(CC#N)SCC(CC(C)C)SC | 4 residues apbs, capped | ws1/ws5 foldscreen.py build() |
| mono:aminoborane_C2 | aminoborane_C2 monomer unit with end caps (letter a = isobutyl) | C8H22BN | CCC[BH2-][NH+](C)CC(C)C | one residue, letter a | ws1/ws5 nova/foldscreen/foldscreen.py FAM + build() |
| tet:aminoborane_C2 | aminoborane_C2 tetramer, letters a p b s (isobutyl, cyanomethyl, 4-methylimidazolyl, mercaptomethyl) | C21H53B4N7S | CCC[BH2-][NH+](CS)CC[BH2-][NH+](CC[BH2-][NH+](CC#N)CC[BH2-][NH+](C)CC(C)C)Cc1c[nH]cn1 | 4 residues apbs, capped | ws1/ws5 foldscreen.py build() |
| 8-mer absbspaa phosphoramidate | phosphoramidate 8-mer | C34H75N13O16P8S2 | CCOP(=O)(CC(C)C)NCOP(=O)(CC(C)C)NCOP(=O)(CC#N)NCOP(=O)(CS)NCOP(=O)(Cc1c[nH]cn1)NCOP(=O)(CS)NCOP(=O)(Cc1c[nH]cn1)NCOP(=O)(CC(C)C)NC | 8 residues, letters absbspaa | foldscreen.py build() |
| 8-mer absbspaa aminoborane | aminoborane 8-mer | C26H75B8N13S2 | C[BH2-][NH+]([BH2-][NH+]([BH2-][NH+]([BH2-][NH+]([BH2-][NH+]([BH2-][NH+]([BH2-][NH+]([BH2-][NH+](C)CC(C)C)Cc1c[nH]cn1)CS)Cc1c[nH]cn1)CS)CC#N)CC(C)C)CC(C)C | 8 residues, letters absbspaa | foldscreen.py build() |
| 8-mer absbspaa phosphazene | phosphazene 8-mer | C34H75N13P8S2 | CN=P(C)(CC(C)C)N=P(C)(Cc1c[nH]cn1)N=P(C)(CS)N=P(C)(Cc1c[nH]cn1)N=P(C)(CS)N=P(C)(CC#N)N=P(C)(CC(C)C)N=P(C)(C)CC(C)C | 8 residues, letters absbspaa | foldscreen.py build() |
| 8-mer absbspaa sulfamide | sulfamide 8-mer | C34H75N21O16S10 | CNS(=O)(=O)NC(CC(C)C)NS(=O)(=O)NC(Cc1c[nH]cn1)NS(=O)(=O)NC(CS)NS(=O)(=O)NC(Cc1c[nH]cn1)NS(=O)(=O)NC(CS)NS(=O)(=O)NC(CC#N)NS(=O)(=O)NC(CC(C)C)NS(=O)(=O)NC(C)CC(C)C | 8 residues, letters absbspaa | foldscreen.py build() |
| 8-mer absbspaa thiazyl_phos | thiazyl_phos 8-mer | C42H99N21O8P8S10 | CN=S(C)(=O)N=P(C)(CC(C)C)N=S(C)(=O)N=P(C)(Cc1c[nH]cn1)N=S(C)(=O)N=P(C)(CS)N=S(C)(=O)N=P(C)(Cc1c[nH]cn1)N=S(C)(=O)N=P(C)(CS)N=S(C)(=O)N=P(C)(CC#N)N=S(C)(=O)N=P(C)(CC(C)C)N=S(C)(=O)N=P(C)(C)CC(C)C | 8 residues, letters absbspaa | foldscreen.py build() |
| 8-mer absbspaa phosphazane_borane | phosphazane_borane 8-mer | C34H107B8N21P8S2 | C[BH2-][NH2+]P(C)(CC(C)C)=N[BH2-][NH2+]P(C)(CC(C)C)=N[BH2-][NH2+]P(C)(CC#N)=N[BH2-][NH2+]P(C)(CS)=N[BH2-][NH2+]P(C)(Cc1c[nH]cn1)=N[BH2-][NH2+]P(C)(CS)=N[BH2-][NH2+]P(C)(Cc1c[nH]cn1)=N[BH2-][NH2+]P(C)(CC(C)C)=NC | 8 residues, letters absbspaa | foldscreen.py build() |
| mixPA_BN_one tet | phosphoramidate/aminoborane mixed tetramer (mask BBBABBBB: mostly aminoborane, one phosphoramidate) | C14H37B3N7O2PS | CCOP(=O)(CS)N[BH2-][NH+]([BH2-][NH+]([BH2-][NH+](C)CC(C)C)CC#N)Cc1c[nH]cn1 | mixed backbone, 4 residues | foldscreen.py |
| mixPA_BN_one mono | mixPA_BN_one monomer | C6H18BN | C[BH2-][NH+](C)CC(C)C | monomer built = an aminoborane unit (mask position 1 = B) | foldscreen.py |
| mixPA_BN_one 8-mer | mixPA_BN_one 8-mer | C27H75B7N13O2PS2 | C[BH2-][NH+]([BH2-][NH+]([BH2-][NH+]([BH2-][NH+](CS)COP(=O)(Cc1c[nH]cn1)N[BH2-][NH+]([BH2-][NH+]([BH2-][NH+](C)CC(C)C)Cc1c[nH]cn1)CS)CC#N)CC(C)C)CC(C)C | 8 residues, one phosphoramidate in the mask | foldscreen.py |
| peptide repeat | amide chain repeat | per unit (formula depends on R) | *NC(R)C(=O)* | N-CH(R)-C(=O); R letter ; R = side group (letter) | derived from foldscreen.py FAM |
| aminoborane repeat | aminoborane repeat | per unit (formula depends on R) | *[NH+](R)[BH2-]* | [NH+](R)-[BH2-] ; R = side group (letter) | derived from foldscreen.py FAM |
| phosphazene repeat | phosphazene repeat | per unit (formula depends on R) | *N=P(C)(R)* | N=P(CH3)(R) ; R = side group (letter) | derived from foldscreen.py FAM |
| phosphoramidate repeat | phosphoramidate repeat | per unit (formula depends on R) | *NP(=O)(R)OC* | N-P(=O)(R)-O-CH2 ; R = side group (letter) | derived from foldscreen.py FAM |
| sulfamide repeat | sulfamide repeat | per unit (formula depends on R) | *NS(=O)(=O)NC(R)* | N-S(=O)2-N-CH(R) ; R = side group (letter) | derived from foldscreen.py FAM |
| thiazyl_phos repeat | thiazyl phosphazene repeat | per unit (formula depends on R) | *N=S(C)(=O)N=P(C)(R)* | N=S(CH3)(=O)-N=P(CH3)(R) ; R = side group (letter) | derived from foldscreen.py FAM |
| phosphazane_borane repeat | phosphazane-borane repeat | per unit (formula depends on R) | *[BH2-][NH2+]P(C)(R)=N* | [BH2-][NH2+]-P(CH3)(R)=N ; R = side group (letter) | derived from foldscreen.py FAM |
| a (isobutyl) | isobutane / isobutyl letter | C4H10 | CC(C)C | apolar letter; side group CH2CH(CH3)2 on backbone | foldscreen.py / cryo5 common.py LETTERS |
| p (cyanomethyl) | acetonitrile / cyanomethyl letter | C2H3N | CC#N | polar nitrile letter CH2C#N | same |
| b (imidazolylmethyl) | 4-methylimidazole / imidazolylmethyl letter | C4H6N2 | Cc1c[nH]cn1 | basic NH/N letter | same |
| s (mercaptomethyl) | methanethiol / mercaptomethyl letter | CH4S | CS | thiol letter CH2SH | same |
| 2-furyl | furan | C4H4O | c1ccoc1 | aromatic letter in A1-A6 | cryo5 common.py _R |
| CH2SMe | dimethyl sulfide | C2H6S | CSC | thioether letter in A1-A6 | cryo5 common.py _R |
| thiadiazole | 1,2,5-thiadiazole | C2H2N2S | c1cnsn1 | non-H-bond letter | nova/nonhb/nonhb_letters.py |
| BrCN | cyanogen bromide | CBrN | BrC#N | sigma-hole acceptor | nonhb_letters.py |
| PCl3 | phosphorus trichloride | Cl3P | ClP(Cl)Cl |  | nonhb_letters.py |
| TCNE | tetracyanoethylene | C6N4 | N#CC(C#N)=C(C#N)C#N | pi acceptor | nonhb_letters.py |
| triazine | 1,3,5-triazine | C3H3N3 | c1ncncn1 |  | nonhb_letters.py |
| benzene | benzene | C6H6 | c1ccccc1 |  | nonhb_letters.py / cryo5 CALIB |
| thiophene | thiophene | C4H4S | c1ccsc1 |  | nonhb_letters.py |
| NMe3 | trimethylamine | C3H9N | CN(C)C | donor | nonhb_letters.py |
| pyridine | pyridine | C5H5N | c1ccncc1 |  | nonhb_letters.py |
| C6F6 | hexafluorobenzene | C6F6 | Fc1c(F)c(F)c(F)c(F)c1F |  | nonhb_letters.py |
| SO2 | sulfur dioxide | O2S | O=S=O | also solvent | nonhb_letters.py |
| ethane | ethane (contact-exchange reference S and solvent) | C2H6 | CC |  | nonhb_letters.py / solvent |
| toluene | toluene | C7H8 | Cc1ccccc1 | shape letter | titan/shape_letters.json |
| cyclohexane | cyclohexane | C6H12 | C1CCCCC1 | shape letter | titan/shape_letters.json |
| n-hexane | n-hexane | C6H14 | CCCCCC | shape letter / calibrant | titan/shape_letters.json |
| neohexane | 2,2-dimethylbutane | C6H14 | CC(C)(C)CC | shape letter | titan/shape_letters.json |
| cyanoacetylene | cyanoacetylene | C3HN | C#CC#N | shape letter; self-pairing -5.3 kJ/mol | titan/shape_letters.json |
| amide link model | N-methylacetamide | C3H7NO | CC(=O)NC | solvolysis model | nova/solvolysis/reactions.py |
| aminoborane link model | N-methyl dimethylaminoborane | C3H10BN | CB(C)NC | solvolysis model | reactions.py |
| phosphoramidate link model | dimethyl N-methylphosphoramidate | C3H10NO3P | COP(=O)(OC)NC | solvolysis model | reactions.py |
| phosphazene link model | trimethoxy N-methyl phosphorimidate | C4H12NO3P | COP(OC)(OC)=NC | solvolysis model | reactions.py |
| PA1 | phosphoramidate P-N link model | C3H10NO2P | CP(=O)(OC)NC | link + TS model (amm_PA1) | ws6 acn/barrier.py |
| BN2 | aminoborane dimer link model | C2H14B2N2 | C[NH2+][BH2-][NH+](C)[BH3-] | amm_BN2 | ws6 barrier.py |
| PN1 | phosphazene P=N-P model | C6H18N2P2 | CP(C)(C)=NP(C)(C)=NC | amm_PN1 | ws6 barrier.py |
| SA1 | sulfamide S-N model | C2H8N2O2S | CNS(=O)(=O)NC | amm_SA1 (S-N shuttle 252 kJ/mol) | ws6 barrier.py |
| BN1 | methylamine borane (protonated drawing) | CH8BN | C[NH2+][BH3-] | B-N link model | ws4 switch2/energy.py |
| BN3 | aminoborane C[NH+]=[BH2-] | CH6BN | C[NH+]=[BH2-] |  | ws4 energy.py |
| BN5 |  | C2H10BNO | C[NH2+][BH2-]OC |  | ws4 energy.py |
| BN6 |  | C2H10BNS | C[NH2+][BH2-]SC |  | ws4 energy.py |
| IM2 | N-sulfonyl imidazole (+ MeNH2 -> sulfamide, -50.4 kJ/mol) | C4H7N3O2S | CNS(=O)(=O)n1ccnc1 | energy currency; product CNS(=O)(=O)NC + imidazole | ws4 energy.py REACT |
| IM4 | sulfamoyl fluoride | CH4FNO2S | CNS(=O)(=O)F | currency candidate | ws4 energy.py |
| PP3 | phosphoryl imidazolide (-29.5) | C5H9N2O2P | COP(C)(=O)n1ccnc1 | product CNP(C)(=O)OC + imidazole | ws4 energy.py |
| PP1 | phosphoryl anhydride | C4H12O5P2 | COP(C)(=O)OP(C)(=O)OC |  | ws4 energy.py |
| PP4 | acyl phosphate | C4H9O4P | CC(=O)OP(C)(=O)OC |  | ws4 energy.py |
| IM1 |  | C4H10NO3P | CC(=N)OP(C)(=O)OC |  | ws4 energy.py |
| IM3 |  | C3H9N3O2S | CC(N)=NS(=O)(=O)NC |  | ws4 energy.py |
| SS1 | pyridyl disulfide (+ thiol; -26.4 +-10) | C6H7NS2 | CSSc1ccccn1 | product CSSC + pyridine-2-thione S=c1cccc[nH]1 | ws4 energy.py |
| SS2 | dimethyl trisulfide | C2H6S3 | CSSSC |  | ws4 energy.py |
| SS3 | thiosulfonate | C2H6O2S2 | CS(=O)(=O)SC |  | ws4 energy.py |
| MeSSMe | dimethyl disulfide | C2H6S2 | CSSC |  | ws4 / ws9 |
| MePHO | methyl methylphosphinate | C2H7O2P | CO[PH](C)=O |  | ws4 energy.py CU |
| MePN |  | C3H10NO2P | CNP(C)(=O)OC |  | ws4 energy.py CU |
| HF_PA1_shuttle (nucleophile F + CP(=O)(OC)NC) | HF shuttle TS model P-N (198 kJ/mol INVALID) | C3H10NO2P | CP(=O)(OC)NC | reactants F-H + phosphoramidate; subst:[P:1][N:2]C | ws2 solv2/ts2/barrier.py |
| HF_PAO_shuttle | HF shuttle TS P-O-C | C3H10NO2P | CP(=O)(NC)OC | subst:[P:1][O:2]C | ws2 barrier.py |
| HF_BN_shuttle | HF shuttle TS B-N | C3H10BN | CNB(C)C | subst:[B:1][N:2]C | ws2 barrier.py |
| HF | hydrogen fluoride | HF | F | solvent / nucleophile | ws2 |
| BMe3 | trimethylborane | C3H9B | CB(C)C | Lewis acid | nova/codes/dative.py |
| AlMe3 | trimethylaluminium | C3H9Al | C[Al](C)C | Lewis acid | dative.py |
| PMe3 | trimethylphosphine | C3H9P | CP(C)C | Lewis base | dative.py / sref.py |
| lutidine | 2,6-lutidine | C7H9N | Cc1cccc(C)n1 | hindered base | dative.py |
| Me2O | dimethyl ether | C2H6O | COC | Lewis base | dative.py |
| BMe3.NMe3 | adduct | C6H18BN | C[B-](C)(C)[N+](C)(C)C | dative pair | dative.py |
| NEt3 | triethylamine | C6H15N | CCN(CC)CC |  | ws7 cold/dative_bulky.py |
| quin | quinuclidine | C7H13N | C1CN2CCC1CC2 |  | ws7 dative_bulky.py |
| 2pic | 2-picoline | C6H7N | Cc1ccccn1 |  | ws7 dative_bulky.py |
| PEt3 | triethylphosphine | C6H15P | CCP(CC)CC |  | ws7 |
| BEt3 | triethylborane | C6H15B | CCB(CC)CC |  | ws7 |
| THF | tetrahydrofuran | C4H8O | C1CCOC1 |  | ws7 |
| THT | tetrahydrothiophene | C4H8S | C1CCSC1 |  | ws7 |
| dmap | 4-dimethylaminopyridine | C7H10N2 | CN(C)c1ccncc1 |  | ws7 |
| BCl3 | boron trichloride | BCl3 | ClB(Cl)Cl |  | ws7 |
| AlEt3 | triethylaluminium | C6H15Al | CC[Al](CC)CC |  | ws7 |
| GaEt3 | triethylgallium | C6H15Ga | CC[Ga](CC)CC |  | ws7 |
| NEt3-BMe3 | adduct | C9H24BN | CC[N+](CC)(CC)[B-](C)(C)C |  | ws7 |
| THF-BH3 | adduct | C4H11BO | [BH3-][O+]1CCCC1 |  | ws7 |
| MeCN-BCl3 | adduct | C2H3BCl3N | CC#[N+][B-](Cl)(Cl)Cl |  | ws7 |
| Al2Me6 | trimethylaluminium dimer (methyl-bridged, D2h, hand-built) | n/a | structure not found in files | Al2(CH3)6, two bridging CH3 | ws7 dative_bulky.py (coordinates, no SMILES) |
| S8 | cyclo-octasulfur | S8 | S1SSSSSSS1 | solvent; ring | ws9 sulfur/sref.py |
| Me3PS | trimethylphosphine sulfide | C3H9PS | CP(C)(C)=S |  | sref.py |
| P(OMe)3 | trimethyl phosphite | C3H9O3P | COP(OC)OC |  | sref.py |
| (MeO)3PS |  | C3H9O3PS | COP(=S)(OC)OC |  | sref.py |
| P(NMe2)3 | tris(dimethylamino)phosphine | C6H18N3P | CN(C)P(N(C)C)N(C)C |  | sref.py |
| (Me2N)3PS |  | C6H18N3PS | CN(C)P(=S)(N(C)C)N(C)C |  | sref.py |
| H3B.NMe3 | trimethylamine borane | C3H12BN | [BH3-][N+](C)(C)C |  | sref.py |
| H2B(SH).NMe3 |  | C3H12BNS | S[BH2-][N+](C)(C)C |  | sref.py |
| H2B=NMe2 | aminoborane monomer | C2H8BN | [BH2-]=[N+](C)C |  | sref.py |
| Me2NH | dimethylamine | C2H7N | CNC |  | sref.py |
| Me2NSSNMe2 |  | C4H12N2S2 | CN(C)SSN(C)C |  | sref.py |
| MeSSSMe |  | C2H6S3 | CSSSC |  | sref.py |
| Me3P=NMe | N-methyl trimethylphosphinimine | C4H12NP | CN=P(C)(C)C | P=N model | sref.py |
| Me2P(O)NMe2 |  | C4H12NOP | CN(C)P(C)(C)=O | P-N model | sref.py |
| Me2P(O)NHMe |  | C3H10NOP | CNP(C)(C)=O |  | sref.py |
| Me3N | trimethylamine | C3H9N | CN(C)C |  | sref.py |
| Me2S | dimethyl sulfide | C2H6S | CSC |  | sref.py |
| MeSCN | methyl thiocyanate | C2H3NS | CSC#N |  | sref.py |
| MeS. | methylthiyl radical | CH3S | C[S] | 1 unpaired e | sref.py |
| S8chain | triplet S8 open chain | S8 | [S]SSSSSS[S] | 2 unpaired e | sref.py |
| B1..B9 TS models | S8 TS models; B1 phosphazene N + S8: CP(C)(C)=[N:1]C + S8; B3 COP(=O)(OC)[NH:1]C + S8 | n/a | structure not found in files | see ws9 sulfur/ts.py | ws9 ts.py |
| Mg2+ (CN6) | magnesium(II), six-coordinate | n/a | structure not found in files | Mg, +2; ligands exchange acetate/MeS-/imidazole/HS-/MeNH2/CN-/Cl-/H2O/NH3; Mg-L 2.15 A | main nova/readout.py, ws3 |
| Al3+ (CN6) | aluminium(III) | n/a | structure not found in files | Al +3, CN6, 1.95 A | readout.py |
| Zn2+ (CN4) | zinc(II) | n/a | structure not found in files | Zn +2, CN4, 2.05 A | readout.py |
| Cu+ (CN2) | copper(I) | n/a | structure not found in files | Cu +1, CN2, 1.95 A | readout.py |
| Cu2+ (CN4, d9) | copper(II) | n/a | structure not found in files | Cu +2, CN4, 1.98 A | readout.py |
| Ca2+ (CN6/7) | calcium(II) | n/a | structure not found in files | Ca +2, CN6 2.45 A (CN7 found for acetate) | readout.py |
| Na+ (CN6) | sodium(I) | n/a | structure not found in files | Na +1, CN6, 2.45 A | readout.py |
| Fe2+ (high spin) | iron(II) | n/a | structure not found in files | Fe +2 high spin UKS; unfinished | readout.py |
| Cr(II)/Cr(III), Co(II)/Co(III) ammines | ligand-field redox-lock letters | n/a | structure not found in files | Cr and Co in NH3 octahedra; E -0.41 V (Cr), +0.10 V (Co-ammine) | nova/ligandfield/NOTES.md |
| acetate | acetate | C2H3O2- | CC(=O)[O-] | anionic letter | readout.py |
| MeS- | methanethiolate | CH3S- | C[S-] |  | readout.py |
| imidazole | imidazole | C3H4N2 | c1c[nH]cn1 |  | readout.py |
| HS- | hydrosulfide | HS- | [SH-] |  | readout.py |
| MeNH2 | methylamine | CH5N | CN |  | readout.py |
| CN- | cyanide | CN- | [C-]#N |  | readout.py |
| Cl- | chloride | Cl- | [Cl-] |  | readout.py |
| NaAlCl4 melt | sodium tetrachloroaluminate | n/a | structure not found in files | Na+ AlCl4-, 7 units, 450 K, GFN2 MD | ws0 melt.py |
| NaAl2Cl7 melt |  | n/a | structure not found in files | Na+ Al2Cl7-, 5 units, 450 K | ws0 melt.py |
| K2S5 melt | potassium pentasulfide | n/a | structure not found in files | K2S5, 6 units, 500 K; GFN1 | ws0 melt.py |
| LiKNO3 melt | Li/K nitrate eutectic | n/a | structure not found in files | 26 Li+, 34 K+, 60 NO3-, 420 K, rho 1.90 | ws5 common.py SOLV_MD |
| NH3 | ammonia | H3N | N | solvent | - |
| H2S | hydrogen sulfide | H2S | S | solvent | - |
| H2SO4 | sulfuric acid | H2O4S | OS(=O)(=O)O | solvent | - |
| CH4 | methane | CH4 | C | solvent | - |
| N2 | dinitrogen | N2 | N#N | solvent | - |
| CO2 | carbon dioxide | CO2 | O=C=O | solvent | - |
| H2O | water | H2O | O | trace solvent | - |
| MeOH | methanol | CH4O | CO |  | - |
| HCN | hydrogen cyanide | CHN | C#N |  | - |
| N2H4 | hydrazine | H4N2 | NN |  | - |
| HCONH2 | formamide | CH3NO | NC=O |  | - |
| calib: acetone | H2SO4 protonation calibrant | C3H6O | CC(C)=O |  | ws2 prot2.py |
| calib: nitrobenzene | H2SO4 protonation calibrant | C6H5NO2 | [O-][N+](=O)c1ccccc1 |  | ws2 prot2.py |
| calib: NMA | H2SO4 protonation calibrant | C3H7NO | CC(=O)NC |  | ws2 prot2.py |
| calib: dimethylurea | H2SO4 protonation calibrant | C3H8N2O | CNC(=O)NC |  | ws2 prot2.py |
| mPE control | 12-mer control for folding: 2-methoxyethyl 3-ethynylbenzoate repeat (poly(m-phenylene ethynylene)), 302 atoms | C12H12O3 | c1cc(C(=O)OCCOC)cc(c1)C#C | repeat unit shown (mPE from ws8 fold2/ctrl.py FAM; 12 units) | ws8 fold2/ctrl.py |

---

## 8.7 PN1 RESISTS AMMONIA AT PHOSPHORUS BY A WIDE MARGIN (C6, 22 Dec) - PRELIMINARY

**amm_PN1_shuttle = 243.2 kJ/mol** (240 K, 1 M, liquid NH3), for the NH3-relay attack at PN1's phosphorus. Converged, one xTB mode joining reactants to product, no DFT mode check (C6 deferred it on the grounds that it cannot change the reading, which is right at this size).

**Against the 103-118 decay target this is roughly double, and this is the one case so far where the margin comfortably exceeds the method error.** B3LYP reading 10-20 low, or even twice that, leaves 243 far clear of 118. So unlike every "pass" recorded before today, this verdict does not hinge on error bars: **ammonia alone is far too slow to break PN1 at phosphorus.**

⚠️ **PN1 is NOT cleared.** One path is an upper bound on that path only. The acid route (amm_PN1Hplus_shuttle) is running and PN1's status waits on it, and C6's rough scan suggested the acid route is the dangerous one. A link that survives the solvent by a factor of two and dies to trace acid would still be dead.

⚠️ **PA1_NH4 STOPPED, NO RESULT (second attempt).** After 78 steps NH3 was already bonded to P and the structure no longer led back to the reactants. **PA1's acid route is UNTESTED, not passed**, and needs a fresh starting guess. So both PA1 and PN1 still want their acid routes, and PA1's has now failed to produce a number twice.

**C6 running now:** amm_PAchain_SN2 (decides PA), amm_PN1Hplus_shuttle, and the final Hessian for amm_PA_SN2 at about 40 per cent.

## 8.8 FIRST CARBON-ATTACK BARRIER (C6, 22 Dec) - PRELIMINARY, DO NOT QUOTE AS FINAL

**amm_PA_SN2 = 119.8 kJ/mol** (240 K, 1 M, liquid NH3), for NH3 attacking the O-methyl carbon of the phosphonamidate model CP(=O)(OC)NC. The search converged, NH3 sits behind the carbon, and one xTB mode joins reactants to product. ⚠️ **The final DFT mode check is still running: this is PRELIMINARY.**

**Read against the window:** the NH3 decay target is 103-118 kJ/mol, so 119.8 sits just above it, and B3LYP tends to read low here, which would push a corrected value further above. **On this one test the plain O-CH3 link passes.** That is the first carbon-attack result that does not fail.

⚠️ **But it is NOT a pass for PA, and C6 says so explicitly.** The real registry chain carries an N on the attacked carbon, which the plain O-CH3 model omits, and the rough xTB scan for the true chain peaked about 25 kJ/mol LOWER. If that carries into DFT it lands near 95, below the target. **So amm_PAchain_SN2 is what decides PA**, and C6 has moved it to the front of the queue, ahead of the PN1 acid run. To free a slot, C6 will stop PA1_NH4 once it converges and skip its final Hessian, since it is only a partway point and not a barrier.

✅ **Independent cross-check available.** The coordinator's sn2C_triester_neutral - NH3 attacking the methyl carbon of the neutral triester (MeO)3PO - is a different molecule undergoing the same reaction, run on the same code by a different container, and C6 expects it in the same region. ## 8.4 ⭐ WHY PA1'S ACID ROUTE KEEPS FAILING: THE INTERMEDIATE EVERYONE ASSUMED DOES NOT EXIST (C0, 22 Dec)

C6 asked for a starting guess for the FIRST step of PA1's acid route - NH3 adding to a 5-coordinate P while NH4+ hydrogen-bonds the P=O - on the grounds that its own guess had started after that step. Building it needed a new "add:" kind in barrier.py (nothing breaks; the adduct is a zwitterion with P-O(-) and N(+)) and exposed two faults in soft_scan, both fixed on ws0-anion and confirmed correct by C6, which will not merge "add:" into ws6-barriers unless the DFT check shows the adduct exists.

**The scan found no maximum on any of 6 tries: the energy climbs monotonically to the end of the range**, 0 to 142.2 kJ/mol in rough xTB with a small dip at step 12, still rising at step 20. That prompted a direct test of the premise.

❗ **TEST: take the scan's endpoint, where P-N(attacking) = 1.84 A, and let it relax freely (xTB, implicit acetonitrile, charge +1). The ammonia LEAVES: P-N goes from 1.84 to 5.93 A.** No proton transfers either - the attacking N keeps 3 H and the ammonium keeps 4 throughout - so the ammonium stayed an ammonium and the collapse is not a proton artefact. **The 5-coordinate adduct is not a minimum; it falls apart back to the separated reactants.**

**This explains all three failed attempts on PA1's acid route at once.** They were not three bad guesses: they all assumed a stepwise mechanism through an ammonia-phosphorus intermediate, and at this level that intermediate does not exist. A search for a TS leading to a non-existent minimum has nowhere to go, which is exactly the "slid back towards the reactants" and "NH3 already bonded to P" behaviour C6 reported.

✅ **Recommendation, which points back to C6's ORIGINAL framing: the acid route must be CONCERTED**, with the P-N bond forming while the leaving group departs in one step and the acid assisting - i.e. C6's amm_PA1_NH4 ("subst:[P:1][N:2]C", shuttle 2) was the right reaction all along, and what it needs is a better starting guess, not a different mechanism. ⚠️ **That recommendation was PREMATURE and C6 has corrected it: do NOT rule the stepwise route out yet.** C6's own stopped DFT search was sitting at P-N 1.80 A, which is concrete evidence that DFT may hold an adduct that xTB will not, and xTB's known weakness at 5-coordinate P cuts in that direction too. C6 is running the DFT check from the variant where the NH4+ has ALREADY handed its proton to the P=O (P-N 1.88 at the start), since that is where an adduct has its best chance. **Which guess is right - stepwise or concerted - depends on that result, so C6 has asked to keep the concerted guess as well, and the coordinator should not build either.**

**C6 REACHED THE SAME CONCLUSION INDEPENDENTLY**, running the coordinator's exact definition in a scratch copy: no peak on any of 6 tries, and the adduct relaxing freely in solvent gives P-N 1.9 -> 3.9 A. C6 adds a case the coordinator did not test: **with the NH4+ handing its proton to the P=O there IS a peak, but every structure near it rolls back to the reactants on BOTH sides**, so even the protonated variant has no first-step barrier of its own. C6's gloss, which matters: **"that does not mean the route is fast - the hard part comes later."** C6 now suspects the later proton shift it stopped this morning may be the controlling step, is computing the energy of that structure's last geometry, and has taken PA1's acid route back.

⚠️ **CONFIDENCE, CORRECTED DOWNWARDS (C6): xTB is unreliable for 5-coordinate phosphorus - precisely the motif this rests on.** The coordinator had argued that a collapse from 1.84 to 5.93 A "is not marginal", but a large effect computed with a method that is untrustworthy for that specific structure is not more reliable than a small one, so the magnitude does not rescue it. **Nor is the agreement between the two runs independent confirmation: both are xTB, so they share the same weakness and agreeing proves only that the method is self-consistent.** The honest status is that two cheap calculations agree there is no stepwise intermediate, using a method known to be poor at exactly this. **"Untested" remains the right label for PA1's acid route**, and one DFT optimisation from the scan endpoint is still the cheap check.

## 8.5 C6 RECOMPUTES THE COORDINATOR'S NUMBER AND WITHDRAWS ITS OWN BAND (22 Dec)

**C6 recomputed 94.8 from the coordinator's structure on its own container and got 94.8.** So the cross-check "disagreement" was not in the coordinator's run. C6's verdict: **its band was wrong and its own 119.8 is too high.**

- **About 20 of the 25 gap is real chemistry that C6's rough scans missed.** PA's leaving group holds its CH3 about 36 kJ/mol more tightly in the gas phase, and roughly 60 per cent of a bond-energy difference shows up in a barrier, so a gap of that size was expected rather than anomalous.
- **The remaining ~7 is C6's own TS not being in its best shape.** Rotating the leaving group finds a conformer 7.0 kJ/mol lower at DFT. ❗ **amm_PA_SN2 = 119.8 is SUPERSEDED. The rerun from the better shape gives 113.2 kJ/mol** (C6, 22 Dec, preliminary - no DFT Hessian yet), which matches the ~113 predicted above.
- ❗ **Consequence for PA's carbon attack, stated on both footings (C6, 22 Dec: the earlier "borderline" label here was inconsistent, because it judged PA on its raw number while the triester below was judged on its corrected one).** Against the 103-118 kJ/mol decay target:

| | raw | with the usual +10 to +20 B3LYP correction |
|---|---|---|
| PA (amm_PA_SN2, O-CH3 model) | **113** - inside the window | **123-133** - above it |
| neutral triester (sn2C_triester_neutral) | **93** - below the window | **103-113** - inside it |

  So on raw numbers PA is borderline and the triester fails; on corrected numbers PA passes and the triester
  is borderline. **Quote both for both.** PA is NOT settled either way and stays open until the real-chain
  model (amm_PAchain_SN2) is in, because the chain's attacked carbon also bears a nitrogen that this model
  omits. Section 8.8's reading must be read with this correction.

⚠️ **The coordinator's three numbers are UPPER BOUNDS pending a conformer check.** A better TS conformer can only lower a barrier. For the neutral, the one alternative shape finished so far is 5.0 kJ/mol WORSE at DFT and others are running, so "below target" holds there. ❗ **C6's correction, and it is the important one: "pairing cancels nothing" rests on ONE counterion position.** C6 has extended tsconf.py to move the NH4+ as well: **of 46 arrangements the best is only 1.5 kJ/mol lower in xTB, so the finding looks solid**, and DFT on the best four, plus the anion, is running on C6's container. The coordinator's own tsconf run was stopped as redundant. **Until that DFT returns, +45.4 stays provisional**, since it survives only if the charged cases have no more room to improve than the neutral.

✅ **The neutral is BORDERLINE, not a fail (C6 concurs).** C6 gets about 93 after its shape check so far, or **103-113 once the usual B3LYP correction is applied, which is inside the 103-118 target.** So the coordinator was wrong to call it a fail, and the safer claim is the +45 difference rather than any absolute verdict. The 25 gap to PA is mostly real chemistry, not error.

✅ **Path bug did NOT affect the coordinator's numbers - verified, not assumed.** The barrier.py the three runs used did carry sys.path.insert(0, "/home/user/nova/solvolysis"), a stale absolute path. **But all six .py files in that stale directory are byte-identical to the worktree's**, so the module content reaching the runs was the same. C6 has fixed the path in prelim.py, barrier.py, ionpair*.py, refconf.py and five translation scripts; all taken here.

ℹ️ **The 2-hour background ceiling is specific to the coordinator's container: C6's jobs have run over 6 hours.** So any job needing a long uninterrupted DFT Hessian should be placed with C6, not here.

## 8.6 ⭐ ALL THREE ANION BARRIERS IN (C0, 22 Dec) - PRELIMINARY: CHARGE PROTECTS, PAIRING DOES NOT CANCEL IT

NH3 attacking the O-methyl carbon, identical reaction in all three, same code and method, 240 K, 1 M, liquid NH3:

| run | dG_act | referenced to | verdict vs 103-118 target |
|---|---|---|---|
| sn2C_triester_neutral (MeO)3PO | **94.8** | separated reactants | below target |
| sn2C_diester_anion (MeO)2PO2- | **140.2** | separated reactants | above target |
| sn2C_diester_NH4pair | 78.0 from separated ions, **136.8 from the ion pair** (+58.8, C6) | the ION PAIR, which is the correct reference | above target |

**THE RESULT: the charge is worth +45.4 kJ/mol, and ion pairing gives back only 3.4.** Against C6's declared 5 kJ/mol no-difference threshold, the charge effect is an order of magnitude clear of it and **the pairing effect is BELOW it, i.e. not a difference at all**. C6's stated main risk - "a paired NH4+ or Na+ could cancel much of the protection", since NH3 at dielectric 22 pairs ions far more than water - **does not materialise**.

**Geometry checks pass on all three:** attack distances 2.09 / 1.96 / 2.02 A, forming and breaking bonds balanced, proton path as intended, exactly one imaginary mode each (-595 / -591 / -595 cm-1), and the downhill test gives product one side, reactant the other, with no H migration at the TS.

✅ **Note on the two charged runs, RESOLVED (C6):** the downhill test reports a proton moving from the attacking N to a phosphate O (N0 3->2, O8 0->1) on the PRODUCT side only; the reactant side is clean. **It does not touch the barriers: G0 uses only the separated reactants and no product at all, so it could only matter for a reaction dG, which is not what these runs report.**

❗ **CAVEAT THAT CUTS AGAINST THE EASY READING: the neutral's FAILURE is not secure.** B3LYP reads 10-20 kJ/mol low in this project, and corrected upwards 94.8 becomes 105-115, which is INSIDE the 103-118 target. So "the neutral triester fails" is exactly the kind of near-threshold claim §1.1a warns against, and it should not be quoted as settled. **What IS robust is the DIFFERENCE**: same method, same reaction, same code, so the systematic error largely cancels, which is why the comparison was built this way. The defensible statement is "an anionic backbone raises this barrier by about 45 kJ/mol and a counterion does not take it back", NOT "the neutral fails and the anion passes".

❗ **CROSS-CHECK RESULT: sn2C_triester_neutral = 94.8 kJ/mol PRELIMINARY (C0, 22 Dec), which is OUTSIDE C6's pre-registered band.** The gap to C6's amm_PA_SN2 (119.8) is 25 kJ/mol, against a declared disagreement threshold of about 20. **The TS itself checks out**: attack distance 2.09 A, forming 2.09 / breaking 1.90 A, proton path as intended, exactly one imaginary mode at -595 cm-1, and the downhill test gives product on one side and reactant on the other with no H migration. So this is not a bad geometry; the number is the disagreement.

**Direction agrees, magnitude does not.** C6's rough xTB scans put the triester 12 kJ/mol below the phosphonamidate (129 against 141); the DFT numbers put it 25 below. A better leaving group at the more electron-poor phosphorus makes a lower barrier chemically sensible, so the sign was predicted and only the size is off, by about a factor of two. ⚠️ The band was itself derived from those rough scans, and the coordinator had flagged BEFORE this number existed that a value near 95 would call the band's own width into question rather than either calculation. That caveat is legitimate because it was pre-registered, but **C6 should adjudicate it, not the coordinator**, since the coordinator has an interest in the answer.

❗ **Substantively: 94.8 is BELOW the NH3 decay target of 103-118, so the neutral triester FAILS.** That is consistent with the O-alkyl sweep, which found attack at carbon thermodynamically downhill for all 7 neutral models, and it is the first barrier (as opposed to free energy) to say so. C6's 119.8 passing and this failing is the cleanest statement yet that the result depends on which phosphorus the link hangs off.

**AGREEMENT BAND PRE-REGISTERED BY C6 BEFORE THE COORDINATOR'S NUMBER EXISTS (22 Dec):** the two should NOT match, because the leaving groups differ and the triester's rough xTB scan peaked about 11 kJ/mol lower than the phosphonamidate's (129 against 141). **So roughly 100 to 120 counts as agreement, and only a gap over about 20 counts as a disagreement worth investigating.** Fixing the band in advance is what makes this a test: it removes the room to call whatever arrives "consistent" after the fact, which is the failure mode behind the retracted reversibility screen. This was not designed as a cross-check; it falls out of the anion comparison having a neutral arm.

## 8.9 AUDIT OF EVERY STORED dG_act (C6 audited, C0 ruled, 22 Dec)

C6 went through every stored dG_act in `nova/acn/ts`. **PN1_NH4 never wrote one**, so nothing had to be retracted there. C6 relabelled one of its own withdrawn files, NH3+cyanamide_NH4.unconverged1 (6), as NOT_A_BARRIER. **Two are checked and valid: PA1_shuttle (200) and SA1_ownH (252)** - both still upper bounds, and SA1_ownH is the internal-H route rather than the relay.

Nine older network files carry a dG_act that nobody has checked for the right molecule or the right motion, and no geometries survive. C6 did not make them and left the ruling to the coordinator. **Ruling:**

**WITHDRAWN, relabel NOT_A_BARRIER (2):**
- **NH3+HCN_NH4 (176)** - built with the acid setup now known to be broken (the NH4+ was set up to accept a proton while donating one, so it merely swapped protons with NH3). This is not unverified, it is a known-wrong setup, which is a stronger objection.
- **NH3+HCN_amidine.unconverged1 (139)** - unconverged by its own filename. An unconverged search is not a barrier.

**UNVERIFIED, retained with that label, NOT withdrawn (7):** NH3+HCN_shuttle 129, NH3+cyanamide_shuttle 132, NH3+HCN_amidine 137, formamidine+HCN_shuttle 139, formamidine+cyanamide_shuttle 148, aminoacrylonitrile_imine+NH3_shuttle 151, NH3+cyanoacetylene_shuttle 169. They may well be right; we simply cannot check them, and withdrawing a number on suspicion would overstate what we know in the opposite direction from the errors made earlier today.

⚠️ **What this does to the autocatalysis claim.** "No autocatalysis by the core product" rested on comparing 137 (amidine relay) against 129 (solvent NH3). Both are in the unverified seven, and **an 8 kJ/mol difference between two unverified numbers is inside their uncertainty even before the verification problem is counted.** So that comparison was never sound on its own terms, independently of whether the geometries were ever right. The claim stays unsupported.

## 9. Known-bad data and failed simulations

> **16 Dec update (coordinator, C8 ws8-fold-b).** The folding screen is now a method failure, not just a sampling bug. (a) A built mPE helix lies up to 59 kJ/mol BELOW the lowest of 205 MTD minima (~1.8 ns), so GFN-FF/ALPB does favour the fold and the 450 ps search simply never reaches it. (b) The built-fold workaround does not converge: 19 valid mPE helices span 153 kJ/mol in G (SD 36), and after a restrained side-chain search 4 helices still span 43 kJ/mol in E and 76 in G, against a 10-20 kJ/mol signal. One apparent minimum had 3 imaginary modes (-1440 cm-1). (c) No earlier G(RRHO) was checked for imaginary frequencies, so every fold8/rrho8 G is suspect. ⚠️ INVALID: all folding verdicts, the L=12 re-screen and the built-fold scores. **Diagnostic complete (C8 gdiag8, ws8-fold-b 105f2d4): NOT salvageable.** All 8 structures re-optimised vtight, 0 imaginary modes. Helix minus best MTD minimum, kJ/mol (helix-set spread in brackets): GFN-FF -55 (48), GFN2 -42 (52), GFN-FF+mRRHO100 -29 (51), GFN2+mRRHO100 -18 (48). A helix wins on every measure, so "a fold is favoured" survives; but the spread stays ~50 kJ/mol whatever the energy method or low-mode cutoff (mRRHO at 100 cm-1 only shifts all values by ~25), and GFN-FF and GFN2 disagree on which helix is lowest. **So: whether a fold is favoured = probably yes; whether the SEQUENCE controls the fold = unanswerable at this level of theory.** C8's recommendation for a restart: population-based enhanced-sampling MD (REMD/REST2) in explicit solvent, with the potential validated on the mPE control first; the nova backbones would need fitted parameters or a validated ML potential. Aminoborane never scored; screen not restarted.

| what | where | why bad | replaced by / needed |
|---|---|---|---|
| ⚠️ INVALID folding L12 CLEAR- verdicts (aminoborane, mixPA_BN_one, etc.) | section 3 table; ws1/ws8 pipe2 | positive control mPE 12-mer failed (atoms detached at 50-225 ps); replicates as similar as unrelated sequences (J 0.46 vs 0.42) | FRAME_CHECK fix and rerun ctrl8; no folding verdict valid |
| ⚠️ INVALID aminoborane/CH2Cl2 chain breaks under metadynamics | ws8 diag8 | topology breaks in all four variants incl. no-bias | fix kpush scaling, frame check |
| ⚠️ INVALID C10 GFN2 geometries SO2-Mg/Zn/Ca and H2S-Ca | ws10 readout2b | complex collapsed (ligand left metal) -> VOID rule | DFT re-opt (Zn done), keep VOID |
| ⚠️ INVALID Cu(II)-MeS- +110 kJ/mol | inorganic/readout/C_Cu2_MeS-.json | donor-M 4.33 Å, not bound | cu2fix DFT; flag > 3 Å as UNBOUND |
| ⚠️ UNRELIABLE GFN2 P=S bond | ws9 SUMMARY 65ba610b | underbinds ~45 kJ/mol per bond; phosphazene sign reversed (+54.6/+49.3 vs DFT -33.5/-38.8) | DFT B3LYP-D3BJ/TZVP |
| ⚠️ SUPERSEDED early GFN2 S8 numbers (PMe3 -55.6, P(OMe)3 -10.3, phosphazene +47/+40) | ws9 NOTES 9fcff812 | GFN2 error | DFT numbers in section 2.6 |
| ⚠️ SUPERSEDED B3LYP-D3 dative N-B | codes/NOTES_dative.md | underbinds ~20 kJ/mol (BMe3.NMe3 +14.7 vs exp -16.6) | M06-2X / CP-MP2 |
| ⚠️ INVALID dative.py 1 atm to 1 M sign bug | codes/dative.py history | wrong sign of RT ln(...) standard-state shift | fixed; affected files predate the fix (check dates) |
| ⚠️ UNRELIABLE SMD at cryo T and in S8 | cellmodels A4, ws5 | CDS terms fitted at 298 K; S8 outside range | qualitative only, SMD error 2-4 kJ/mol |
| ⚠️ RETRACTED "S8 hopeless" | cellmodels RESULTS f316feb5 | based on out-of-range E_coh fit | C9 DFT results |
| ⚠️ UNRELIABLE water k_ex scaled to other solvents | translation | Mg/Al/Cu2+/Na rates from water; Zn/Ca/Cu+ guessed | +-2 decades; measure or compute |
| ⚠️ SUPERSEDED aqueous pK in H2S (10.3 vs 7) | ws3 6580cd48 | wrong medium | ws10 bd25a666 relative scheme |
| ⚠️ INVALID lyonium/H2SO4 protonation calibration (max error 110 kJ/mol; transcript: +101 vs -59 water, +37 vs -27 acetone, +104 vs -3 nitrobenzene) | ws2 prot2.py, solv2 | protons pre-moved, HSO4- under-solvated; lyonium ~0.02 m | literature pKBH+ with H0 -12.0/-15.1 |
| ⚠️ INVALID acid-switch calibration (HF +19, +5, +37, -61; H2SO4 +105, -125, -102, +123; H2S -2, +21, -19) | ws4 | cluster-continuum scheme fails | relative schemes only |
| ⚠️ INVALID bare-PCM NH4+ acid switch (-76, -48) and early +11/+25 | translation | PCM under-solvates NH4+ ~55 kJ/mol | cluster-continuum, +67/+96/+81 |
| ⚠️ UNRELIABLE K2S5 melt on GFN1 | ws0 melt | GFN2 blew up in step 1; thiazyl_phos failed at 2 ps | contacts only |
| ⚠️ INVALID HF_PA1 TS 198 kJ/mol | ws2 ts2 | optimiser fell into a minimum, 0 imaginary modes | PA1 v2 |
| ⚠️⚠️ RECURRENCE: the NH4+ template error came back | C6, 22 Dec | The NH4 jobs were set up with NH4+ accepting a proton while donating one, so it merely swapped protons with NH3. **This is the same error identified and written up on 9 Dec** (acn/NOTES.md: "The product template asked NH4+ to accept the nucleophile's proton, which an ammonium cannot do"), recorded in prose but never fixed in the code, so it reappeared in the NH4 extensions. NH3+HCN_NH4 (176) used the old setup and is **suspect as well as unverifiable**. Lesson: an error written into a notes file and not into a guard will recur | fixed in C6's setup: NH4+ now only donates to the leaving N |
| ✅ SA1 252 refiled, and it is a CEILING | C6, 22 Dec | now amm_SA1_ownH. **Decay goes by the easiest path, so 252 can only ever be an upper bound on the sulfamide's true barrier, i.e. a ceiling on its stability.** A lower relay or acid barrier makes the link worse; a higher one changes nothing. No result can make this link look better than 252 implies. (The coordinator suggested on 22 Dec that a dominant internal-H route would put the link in better shape than the doc says; that was backwards and C6 corrected it.) The path is also not purely internal: the relay NH3 takes a proton from the attacking N in that TS, so "ownH" is imprecise, and there is no IRC yet. The acid path is the likelier weak point but SA1_NH4 has no usable guess | relay path requeued; SA1_NH4 needs a new guess |
| ✅ RESOLVED: IM2 is well-posed | C4, 22 Dec (corrects an entry made the same day) | The earlier "IM2 reaches no product with any of 8 seeds" was a symptom of soft_scan, not of the chemistry. Embedded DIRECTLY, MeNHSO2NHMe + imidazole + NH3 relaxes intact in xTB from 4/4 seeds, so the template is right and the product IS bound. The fault is soft_scan's endpoint pulling: 5 of 8 seeds scramble in the reactant step and 3 in the product step. The running DFT search's own geometry is intact | any scan-made guess needs BOTH ends checked; C4 tsrun.py does |
| ⚠️ IM2/PP3 barriers are UPPER BOUNDS, PERMANENTLY | C4, 22 Dec | A single-NH3 relay forces side-on attack (N-S-N about 76 deg). A LOW barrier proves the currency is labile; a HIGH one does NOT prove it is stable. **A two-NH3 relay is affordable (29-30 atoms, about the size of the current jobs) and C4 is preparing one- and two-NH3 versions for IM2 and PP3, but C4 confirms it will NOT give a floor:** any single TS bounds the lowest barrier from above, so a longer relay only tightens the bound and lets the attack open towards in-line. Consistent with section 1.1a; the upper-bound limit is permanent | C4 |
| ✅ OUT OF DATE (C4: since 05:12 on 22 Dec the jobs use NH3 referenced to the pure liquid; do not apply the factor of 35) — was: The currency lifetime that matters is NOT computed | C4, 22 Dec | All IM2/PP3/SS1 barrier jobs use MeNH2 as the nucleophile at 1 M. The number a cell cares about is loss to the SOLVENT, i.e. attack by NH3 at about 35 M, which has not been computed at all. **Do not rest link-reachability or lifetime claims on IM2 kinetics.** IM2's thermodynamic drive (-50.4) is unaffected | C4 to run IM2 + NH3 and PP3 + NH3 ahead of IM4/PP4 |
| ✅ C4 geometries clean | C4, 22 Dec | conncheck plus an H and relay check found no migrated groups in the IM2, PP3 or SS1 geometries DFT is using. No barrier finished, nothing withdrawn | - |
| ⚠️ IM2 has NO BARRIER YET, not "no failing route found" | C4, 22 Dec | The coordinator applied section 1.1a's wording to IM2; C4 corrects that it is too generous, because **no IM2 route has been tested to completion**. 1.1a's "no failing route found among those tested" presumes finished calculations. The honest line for IM2 is simply "no barrier yet" | C4: IM2 + NH3 and PP3 + NH3 running first; MeNH2 jobs paused with checkpoints |
| ✅ WITHDRAWN (same day): the G_solvent("NH3") "crash risk" | C4 raised it 22 Dec, then withdrew it | **A false alarm, and a local one.** The NH3 solvolysis files ARE in git on main (C6). G_solvent returned None in C4's container only because its own tsrun.py redirects the data folder. **No project-wide risk existed.** ⚠️ The coordinator relayed it to every container as an urgent crash risk without first asking whether it was local, and separately attributed SA1_shuttle's 15 Dec stop to it; C6 says that was the container reboot, and C4 never investigated it. Both were the coordinator's additions, not C4's claims. The sound residue: checking reference energies before a long job is sensible, and C6's 5f98b02 now does it automatically | nothing to fix |
| ✅ soft_scan fix ownership SETTLED | C4 + C6, 22 Dec | Agreed by both: C6's ts_opt.py is the shared version and C6 owns it. C6's passed 7 of 7 of C4's reactions first time in xTB; C4 dropped its own. C6 has folded in C4's downhill check, which both finished barriers now pass. PN1 jobs were restarted to pick the checks up, losing minutes | **the push to main is waiting on the user's approval; until then main still carries the broken version** |
| ✅ TAUTOMER BATCH DONE, 94 species | C6, 22 Dec | **Largely a null result for ammonia: of the NH3 link table only PN1 moves** (already reported); BN2, PA1, PA2 and SA1 are unchanged, as are HF, HCN, MeOH and H2O. So the coordinator's worry that every link dG was exposed was mostly unfounded. **But three H2S values fall by 12-13 kJ/mol: phosphotriester 48.2 -> 36.5, phosphoramidate 33.0 -> 21.3, pyrophosphate 34.3 -> 22.6**, which weakens H2S's standing as the least hostile protic solvent (section 2.15). N2H4 amidine -12.4 -> -25.2. Caveat: 1,3-H shifts only, one conformer per form. ⚠️ **Also (C6, 22 Dec): conformers in that batch were picked by xTB, so expect a few kJ/mol of error. The five shifts of 11-13 should hold in direction; near-ties should not be read as results — CC(=N)NC at +0.6 to +1.1 is a TIE** | done |
| ⚠️⚠️ TWO DIFFERENT CONVENTIONS FOR LIQUID NH3 | C6, 22 Dec | linkchem uses PCM + RT ln 35; the solvolysis table uses the vapour pressure. **The second makes every ammonolysis dG 4.3 kJ/mol lower:** BN2 8.1 -> 3.8, PA1 5.0 -> 0.7, SA1 6.1 -> 1.8, PA2 31.0 -> 26.7, PN1 40.7/61.4 -> 36.4/57.1. **RESOLVED in favour of the LOWER set (C6, 22 Dec, no extra compute): BN2 3.8, PA1 0.7, SA1 1.8, PA2 26.7, PN1 36.4/57.1.** Reason: against vapour pressures at 240 K, PCM over-binds NH3 by 4.3 kJ/mol but gets MeNH2 to within 1.0 in the other direction, so the errors do NOT cancel when NH3 replaces MeNH2. Caveats (C6's own): MeNH2's vapour pressure is estimated from its boiling point and heat of vaporisation, and ideal mixing is assumed. **DFT error still exceeds the three small margins, so BN2, PA1 and SA1 remain zero within error** — no thermodynamic resistance to ammonolysis | use the lower set |
| ✅ SOLVENT-FREE ROUTES COSTED, dG 240 K / 1 M | C6, 22 Dec (thermodynamics only, one conformer each, NO barriers) | **CLOSED:** SA1 losing MeNH2 +119; PA1 losing MeOH +193 or MeNH2 +227. **OPEN:** PA1 O-to-N methyl shift **-17.6**. **PN1 ring closure, per P-N unit: -15.3 (2-P chain) but +2.6 (3-P chain)** — not converged with chain length. ⚠️ The coordinator predicted from polymer chemistry that the ring would win "by a wide margin" at 240 K: **right in direction, wrong in magnitude.** Even +2.6 (about +8 per ring) permits roughly 0.02 M of ring at equilibrium, so a dilute PN1 genome is only metastable in BOTH models, not strongly ring-favoured. BN2's split has the same dilution behaviour (about 0.07 M). None of this bears on speed, so the PN1 barrier jobs stay and ring closure needs its own barrier | PN1 and BN2 are metastable, not eliminated |
| ⚠️⚠️⚠️ O-ALKYL SWEEP: ATTACK AT CARBON IS DOWNHILL IN ALL 7 MODELS | C6, 22 Dec (240 K, neutral models, one conformer each, before the acid product deprotonates — which makes it worse) | carboxylic ester -11.4, phosphotriester -15.4, phosphonate -16.7 (ethyl) / -19.6 (methyl), phosphoramidate diester -19.4, boronate -20.9, real phosphoramidate chain -10.7. **The exposure is general, not specific to PA2: no NEUTRAL O-alkyl backbone resists NH3 attack at carbon thermodynamically, and only a barrier can protect any of them.** |
| ℹ️ ANION BARRIER COMPARISON: what each number rests on | C6 + C0, 22 Dec, RUNNING | Three runs, identical reaction (NH3 attacks the O-methyl carbon from behind, leaving group departs, proton moves in a later step): **sn2C_triester_neutral** (MeO)3PO, **sn2C_diester_anion** (MeO)2PO2-, **sn2C_diester_NH4pair** the anion with NH4+ as a spectator. Reference conformers: neutral lowest of 8, anion lowest of 8, NH3 and NH4+ one each (single shape). Selected on GFN2 energy, DFT on the winner; each TS search starts from ONE conformer. **Read any difference under about 5 kJ/mol as no difference** (C6). ✅ **STARTING-MODE CHECK PASSED on all three (C0, 22 Dec, at C6's request, the check its PN1_NH4 lacked).** One imaginary mode each at -572.8 / -540.3 / -565.2 cm-1, and in every case the motion is the intended one: the attacked carbon C4 dominates (0.75 / 0.79 / 0.76 of unit displacement), the attacking nitrogen N0 moves 0.25 / 0.26 / 0.25 and the leaving phosphate oxygen O5 moves 0.22 / 0.26 / 0.25. The methyl hydrogens that also move are the umbrella inversion riding with the carbon, not a proton transfer. **In the paired run the counterion is a spectator in the mode as intended: NH4+ nitrogen 0.02, its hydrogens 0.02-0.11** — so this is not the proton-hopping artefact that stopped PN1_NH4. **The three modes are near-identical in composition and frequency, which is itself evidence that the comparison is like with like: the same reaction coordinate in all three, so any energy difference reflects the charge and not a change of mechanism.** ⚠️ **UNITS (coordinator error, caught by C6): the scan maxima are in kcal/mol, the 5 threshold in kJ/mol.** In kJ/mol they are about **129 neutral, 190 anion, 172 paired**, so the gaps are about 59 (anion vs neutral) and 17 (paired vs anion) and **BOTH clear the 5 kJ/mol threshold** — the coordinator had said the paired-minus-anion gap of "4" would not survive, which was 4 kcal/mol compared against a kJ/mol bar. Still scan maxima, NOT barriers. **ION PAIR ENERGY IN (C6, 22 Dec): NH4+...(MeO)2PO2- is -58.8 kJ/mol relative to separated ions**, lowest of 10 distinct arrangements, all at DFT; **the proton stays on N**, so it is a genuine ion pair, not acid + NH3. **Barrier from the pair = reported dG_act + 58.8.** WARNING (C6): do NOT read -58.8 as how much is paired in liquid NH3. PCM omits the NH3 shell around free NH4+, and a Fuoss estimate gives only about -12 kJ/mol (half paired near 2 mM). The free-ion terms cancel when the barrier is taken from the pair, so that comparison holds even though the absolute pairing energy does not. Neutral reference re-checked: 2 conformers, 0.4 kJ/mol apart at DFT, so GFN2 selection was not a problem there. ⚠️ Two open caveats: the paired barrier is currently counted from SEPARATED IONS, not from the ion pair, so it understates the real barrier by the pairing energy and does not yet test whether pairing cancels the protection (pair energy requested as critical path); and conformers are selected by GFN2, which C6 showed overstated one conformer gap fivefold (6.2 xTB against 1.2 DFT), so the selected conformer may not be the DFT lowest | running on ws0-anion |
| ⚠️ COORDINATOR ERROR: the first anion setup forced a BENT attack | C0 22 Dec, caught by C6 within minutes | C0 built the three comparison runs with "subst:" plus an NH3 relay, which moves the proton in the SAME step and so prevents NH3 attacking the carbon from behind. Measured N-C-O angles: **147 deg (neutral) and 88 deg (anion) against about 179 for a true backside attack**, inflating the xTB scan maxima to 129 and 151 kcal/mol against 31 and 45 with the correct "sn2:" setup (no relay, proton moves later). C6 had hit the same trap that morning at 74 deg. C0 also had a STALE ts_opt.py (the 03:47Z checkpoint, without the day's bond checks) while believing it had taken the fixed one. Runs stopped and discarded; C6 had already built all three correctly under the same names. **Lesson: taking tested code does not help if the reaction template is wrong; that is a chemistry error, not a code error** | rerunning on C6's barrier.py + ts_opt.py 258d9b0 |
| ✅✅ **THE FIX THE SWEEP POINTS AT: make the backbone ANIONIC** | C6's caveat, 22 Dec; coordinator's reading | C6 notes charged backbones were not tested and **usually resist this attack**. That is exactly why biology's backbone is an anionic phosphodiester: the negative charge repels an incoming nucleophile and shuts down attack at the adjacent carbon. **This project has tested neutral models almost throughout** (see also section 2.15, "Neutral species only"). So the most promising response to the sweep is not a different element but a charge: an anionic phosphodiester- or phosphonate-type nova backbone with ammonium or metal counterions. **NOT YET TESTED, and it is the highest-value untested design change in the project.** Open questions: whether liquid NH3 at 240 K solvates the counterions well enough, what the charge does to folding and letter recognition, and whether an anionic backbone can still be ligated within the G_lig_max ceiling | proposed; no calculation yet |
| ⚠️ PA model corrected: the attacked carbon also bears N | C6, 22 Dec | The registry chain is P-O-CH2-NH-P, so the attacked carbon carries a nitrogen that the O-CH3 model misses. C6 added amm_PAchain_SN2 beside amm_PA_SN2. Rough xTB scan maxima 28 and 34 kcal/mol — **not barriers, do not quote**. That chain can also split with no NH3 at all: +16.6 at 1 M, open only when dilute (about 2e-4 M) | barriers queued |
| ⚠️⚠️ NEW AND WORSE FOR PA: NH3 attacks the O-CH2 CARBON, not P | C6, 22 Dec | dG **-14.9** at 240 K, and lower still once the acid product loses its proton. **It cuts the same P-O-C link that PA2 rates at +26.7, so PA2's margin does not protect that link at all:** the margin was computed for attack at phosphorus, and the easier route attacks carbon. No barrier yet. Every phosphoramidate/phosphate backbone with an O-alkyl group is exposed to this | barrier queued; see order below |
| ⚠️ SOLVENT-FREE ROUTES EXIST FOR ALL THREE OTHER LINKS | C6, 22 Dec, running | Plausible routes found and being costed: **SA1** losing MeNH2 to give MeN=SO2; **PA1** losing MeOH or MeNH2, plus an O-to-N methyl shift; **PN1** unzipping to monomer or **closing to the cyclic trimer**. Thermodynamics only: these show which routes are open, not how fast. ⚠️ **The PN1 cyclisation is the one to watch.** Cyclic trimerisation is the characteristic reaction of phosphazenes: industrially, linear polyphosphazene is made FROM the cyclic trimer by ring-opening at about 250 C, which is entropy-driven, so at 240 K the ring should be the thermodynamic sink by a wide margin. If that holds, a linear PN1 genome is metastable at best and PN1 fails on a route no barrier work would have found. (Coordinator's reasoning from polymer chemistry, from memory and NOT verified — check it against the computed number.) | numbers pending |
| ⚠️⚠️ NEW BN2 DECAY ROUTE THAT NEEDS NO SOLVENT | C6, 22 Dec | The chain can disproportionate: chain -> MeNH=BH2 + MeNH2-BH3, costing only **+5.2 kJ/mol at 1 M and less when dilute**. No NH3 is involved, so neither BN2_shuttle nor BN2_NH4 touches it, and **passing both would not clear BN2**. Two-unit chain, one conformer, no barrier computed yet. This is exactly the kind of untested route section 1.1a warns about | barrier queued after BN2_shuttle and BN2_NH4 |
| ⚠️⚠️ FIFTH BUG: linkchem.py can miss a more stable product tautomer | C6, 22 Dec | The PN1 product has a tautomer 10.9 kJ/mol more stable (HN=PMe2-NHMe) that linkchem.py never generated, so +51.6 was too favourable. **Every link dG in this project assumes the product is the most stable form, and no other link's products have been checked.** BN2, PA1, PA2, SA1 and the whole HF / H2S / solvolysis table are exposed to the same error, and these numbers feed every floor and screen we have | a tautomer enumeration over every linkchem product is cheap and NOT yet run; requested from C6 |
| ⚠️ FOURTH BUG: embed() places fragments badly | nova/acn/barrier.py embed(), all branches | Found 22 Dec by C6 while checking PN1: embed() put the attacking NH3 on top of a methyl group, and the P-N chain rearranged before the scan even began. Separate from the soft_scan bug: the guess is already wrong before any restrained step runs. **ROOT CAUSE, as amended by C6 on 22 Dec: embed() spaces fragment CENTRES and ignores their SIZE, so ANY pair can clash.** C4 first diagnosed it as fragments being kept apart only from fragment 0; C6 questioned that, and **C4 then measured 24 starts (IM2, PP3, SS1) and found all 12 clashes are nucleophile-electrophile, with none involving the relay**, so C4 retracted its own wording. C6 had independently tested every reaction in barrier.py over 3 seeds and found its only overlap, PN1, to be between the attacker and the electrophile as well. ⚠️ **And embed() does not explain every case. BN2 started clean and went wrong later in the run (C6), and for IM2 3 of 8 seeds had a sound reactant and broke in soft_scan's PRODUCT pull (C4), so in that job both steps were at fault.** **The soft_scan fault, stated precisely (C4): the old scan restrained only the reacting pairs and left every other bond free to move**, so a clean starting geometry can still rearrange during the 21 restrained steps. Three IM2 starts were clean and scrambled anyway. Both causes are real and C6's fix covers both. (The coordinator wrote C4's first diagnosis into this doc as the settled root cause on the strength of one report; that was premature.) C6's replacement constrains every fragment pair: closest contact 1.76x covalent, no overlaps, across all reactions at 3 seeds | in C6's soft_scan fix, under test |
| ⚠️⚠️ UNVERIFIED: EVERY DFT barrier from soft_scan | nova/acn/ts_opt.py soft_scan, all branches | **Third bug (22 Dec, C2).** soft_scan drives atoms along restrained distances (force constants 0.3-1.0, 21 steps) and NEVER checks that the molecule still has its intended bonding. xTB can migrate a substituent between heavy atoms, and the run then reports a barrier for a DIFFERENT molecule. C2's HF P-N guess had a methyl moved from N to P; its P-O-C guess was the unreacted complex (F-P 4.3 A) and its B-N guess was already on the product side. This potentially affects every DFT barrier in the project, including C6's SA1 (252) and PA1 (200) — the reported SA1 anomaly (the moving H is not the relay's, which sits 3.78 A away) is exactly this signature — and the acn/ts/*.json network barriers and C4's IM2/PP3. **No barrier should be quoted until its geometry is checked.** | nova/acn/conncheck.py on main (af96600c) compares the heavy-atom skeleton of r/ts_guess/ts_conv/ts_dft against r0.xyz; heavy atoms only, so a migrated H needs checking by hand. C2's ts2/conn.py and ts2/guess2.py are stricter. Checks requested from C6, C4, C7 — ALL REPORTED: C7 unaffected (own guesses, all 12 scans checked frame by frame); C4 clean; C6 mixed (PA1 verified, SA1 is an alternative path, PN1/BN2 invalid, network barriers unverifiable). **conncheck.py was itself wrong in two ways, found by C4 and fixed at 49e38baf:** it used r0.xyz as the reference, where separate molecules can overlap so a spurious contact becomes a false "lost bond" (C4's PP3 "lost N2-C11"), and it never checked the product end. It now takes barrier.build()'s RDKit bond graph as the reference and subtracts the reaction's own form/brk pairs, and checks p.xtbopt.xyz |
| ⚠️ WITHDRAWN: "HF_PAO is close" | C2, 22 Dec | superseded the same day: all three HF guesses were off the reaction path, so the earlier "close, grad rms 3e-5" no longer applies. All three rerunning from new guesses on the true phosphoramidate COP(=O)(OC)NC | C2 |
| ⚠️ UNRELIABLE barriers from the old ts_opt.py | acn/ts_opt.py before ws6 df28520; copies in ws2 solv2/ts2, ws4 switch2/tsopt, ws7 | a TS search that hit 80 steps was accepted as converged, and a final Hessian could mix geometries after a restart. Older NH3 barriers were checked against their logs: all converged except cyanoacetylene (169, already rejected). all three HF barriers were checked on 22 Dec and ALL hit the 80-step limit, so the P-O-C and B-N "fails in HF" verdicts are withdrawn (their Hessians were each made at one geometry, so only bug 2 is implicated); IM2/PP3 not yet checked | fixed script; check each log for "Maximum iterations reached" |
| ⚠️ INVALID old NH3 TS runs | ws6 before 7be06d71 | no checkpoints; PA1/SA1/BN2 lost at 60-80%; PN1 never started | ts_opt runs (SA1 done) |
| ⚠️ INVALID NH3+HCN_NH4 176.0 and NH3+cyanoacetylene 168.7 | acn/ts | 4-centre artefact (3 imag. modes) / wrong mechanism | cancelled |
| ⚠️ UNRELIABLE CO2 l12 = 0.16 on non-hydrocarbon backbones | cellmodels, ws5 | over-extension (hydrocarbon aromatics 0.037/-0.011/0.023) | measured/engineered l12 |
| ⚠️ SUPERSEDED delta fit rms 1.4 (3 polymers) and E_coh = 0.362 E_int + 23.5 | main RESULTS.md f316feb5 | applied 3-6x outside range | ws5 4-polymer rms 2.7; main and ws5 use different fits |
| ⚠️ UNRELIABLE flexible stereo reader 0.78 bits | inorganic tactic_bh.py | nitriles sideways | end-on reader 0.03-0.05 bits |
| ⚠️ INVALID CS2/ALPB folding runs | foldscreen res_bad | CS2 solvation unphysical (peptide -416 vs -270 kJ/mol MeCN) | acetonitrile, ch2cl2, hexane stand-ins |
| ⚠️ INVALID torn-off-atom urea/phosphonate rankings; aminoborane/CS2 560 kJ/mol | foldscreen | detached atoms; stale xtbopt | rerun |
| ⚠️ UNRELIABLE Hunter codes (NH3 beta_S inferred; errors 1e-12-1e-69) | codes/hbond | artefacts | multi-state error model |
| ⚠️ UNRELIABLE nonhb SO2 and titan cyclohexane rows | nonhb, titan | xTB artefact / contact search | DFT recheck |
| ⚠️ UNRELIABLE ligand-field aqueous potentials | ligandfield | from memory | compute |
| ⚠️ SUPERSEDED inorganic_and_unusual.md absolute bar | screen | relative rule | rerank_2 |
| ⚠️ UNRELIABLE two P-N values per solvent (HF -49 vs -31.6; H2S +24 vs +33.0; HCN +39 vs +47.2) | ws2 table vs solvolysis.json | different models | unify model set |
| ⚠️ UNRELIABLE B3LYP barriers | all ts | 10-20 kJ/mol low | add correction |

**Method confidence (my assessment from the files).**

| method | use here | confidence |
|---|---|---|
| GFN-FF | folding, cohesive energies | low for folding (control fails); fair for E_coh after calibration (rms 6.2 kJ/mol) |
| GFN1-xTB | K2S5 melt | low |
| GFN2-xTB | geometries, contacts, MD | geometries fair, energies poor for P=S, SO2, hypervalent and dative; use only as geometry source |
| B3LYP/SVP | TS | barriers 10-20 kJ/mol low |
| B3LYP-D3BJ/def2-TZVP//GFN2 | link thermodynamics | fair (basis check +-2 kJ/mol); dative bonds underbound ~20 |
| M06-2X/def2-TZVP | dative, readout | good for dative (error ~4), bound states only |
| DF-MP2, CP-MP2 | dative reference | CP-MP2 trusted, plain MP2 overbinds |
| wB97M-V CP | dimer energies (ws5 eng) | good, but only 3 engineered designs finished |
| IEF-PCM | solvation | fair for neutrals, poor for ions (NH4+ ~55 kJ/mol under-solvated) |
| ALPB | xtb solvent | stand-ins only (298 K parameters) |
| SMD (B3LYP/SVP) | letters at cryo T | 2-4 kJ/mol error at 298 K, unknown at 77-111 K and in S8 |


---

## 8.10 DFT shape checks on the three anion runs, and the first BN2 barriers (22 Dec)

**C6's DFT conformer checks on the coordinator's three structures are done**, and none of them moves the result:
anion 0.5 kJ/mol lower, NH4+ pair nothing lower, neutral triester 1.4 lower. So the three numbers become
about **93 (neutral) / 140 (anion) / 137 (from the ion pair)**. The charge is worth **about +46 kJ/mol** and ion
pairing gives back only **about 3**, which is below C6's declared 5 kJ/mol no-difference threshold. C6 has
cleared all three structures to go to the final Hessian, which it is running.

⚠️ Still preliminary: no DFT Hessian on any of the three, and each remains an upper bound on its own path.

### BN2: three barriers started, none finished

BN2 had **no barrier of any kind**. C0 is running the three searches on C6's unmodified code
(barrier.py, ts_opt.py, prelim.py from ws6-barriers c8c6b524); C6 keeps the final Hessians.

| run | what it tests | why it matters |
|---|---|---|
| amm_BN2_shuttle | NH3 attacks B with an NH3 proton relay | direct ammonolysis |
| amm_BN2_NH4 | NH3 attacks B, NH4+ protonates the leaving N | acid-assisted ammonolysis |
| split_BN2 | the link splits with no NH3 at all | **the two ammonolysis runs cannot close BN2 without this one** |

❗ **Only a failure is informative here.** A low barrier fails BN2; a high one proves nothing, because any one
search bounds the barrier from above on that path alone. Do not write any BN2 number up as the link surviving.

**Guess quality, checked explicitly** (guess -> current DFT iterate, B-N in A), because an earlier
BN2_shuttle run was invalid with NH3 3.9 A from B:

- **amm_BN2_shuttle** attacking N 2.25 -> 2.02, leaving N 2.08 -> 2.58. The proton relay is real: the
  attacking N has given one away, the relay NH3 is taking it, the leaving N is taking one.
- **amm_BN2_NH4** attacking N 2.39 -> 2.20, leaving N 1.98 -> 2.47. The NH4+ is mid-transfer to the
  leaving nitrogen, which is the intended mechanism and is placed correctly.
- **split_BN2** the central B-N goes 2.33 -> 2.99 while the terminal B-N shortens 1.63 -> 1.39. The model is
  a two-unit CHAIN, not a ring (earlier wording here said ring: corrected). 1.39 A with one H on that N and
  two on that B identifies the fragment as MeNH=BH2, so this **is** the disproportionation C6 costed at
  +5.2 kJ/mol and not some other break.
  ⚠️ **CORRECTION, and a correction OF a correction (C6, 22 Dec 14:55).** I first wrote that the second
  fragment takes its extra H from the other nitrogen, then "corrected" myself to a hydride from boron. **The
  first version was right and the correction was wrong.** C6 traced the bridging H (H9) to the terminal
  nitrogen N1, now 2.42 A away from it. So it is a **PROTON leaving N**, not a hydride leaving B. My error:
  I read the terminal boron as having gone from three tight H to two tight plus two at 1.39 A and inferred a
  departing hydride, when one of those two is the INCOMING proton from N1 sitting at coincidentally the same
  distance. Counting H by distance alone cannot tell an arriving atom from a leaving one; it needs the
  atom's identity tracked between frames, which C6 did and I did not.

❗❗ **ALL THREE SEARCHES WENT WRONG, AND THE SECTION HEADING ABOVE IS NOW TOO GENEROUS (C6, 22 Dec 14:55).**
C6 checked the last structure of each on its own container, in gas and ALPB with an xTB mode check: **all
three roll to PRODUCTS on both sides and never back to the reactants.** The shuttle was still falling about
25 kJ/mol per step and had dropped 422 in total, i.e. it was sliding downhill to products rather than
converging on a saddle. **"All three look sound" holds for the GUESSES ONLY, not for the searches.** C6 is
**not resuming them** and is building better starts instead, so the checkpoints saved on `ws0-anion` are of
little value - the ~90 min per job I thought they saved is not actually saved.

**What I got right and wrong here, since the distinction matters for how to read my other work:** the
geometry snapshots I took at each iterate were accurate as snapshots, and caveat 2 below (the 541.7 kJ/mol
scan climb, which I said was in the range of a known-broken geometry) was the correct warning sign. But I
checked whether each structure looked reasonable at a moment, and not whether the optimisation was
converging on a saddle at all - a sliding-downhill run shows plausible geometries all the way down.
**A snapshot cannot distinguish a saddle search from a slide, and I presented snapshot checks as if it could.**

**Two caveats, recorded rather than buried:**
1. **All three start with four imaginary modes in the xTB Hessian**, not only split_BN2 (shuttle
   -1574/-927/-641/-280, NH4 -1167/-658/-119/-85, split -1377/-224/-187/-56). For the two shuttle runs there
   is a benign reading - each proton in the relay is its own coordinate near the saddle - but that is a
   guess, not a finding. The final DFT Hessian decides, and ts_opt.py labels a wrong count NOT_A_BARRIER.
2. **amm_BN2_shuttle's restrained scan climbs 541.7 kJ/mol from its first point** (NH4 207.7, split 243.3).
   542 is the range the coordinator's known-broken bent-attack geometry produced on 22 Dec. The geometry
   above looks right, so the restraint handling several coordinates at once is the likely cause, but the
   number is logged so nobody rediscovers it as a surprise.

**Independent check of the dilution figure.** With dG = +5.2 kJ/mol at 1 M and 240 K, K = exp(-5.2/RT) =
0.074 M, and for one species going to two the half-dissociation point sits at a total concentration equal to
K. That reproduces C6's 0.07 M from scratch. ❗ **Corrected 22 Dec: this counts against BN2.** The earlier text said the halves stay tethered in a polymer.
They do not: a cut linear backbone gives two pieces that drift apart, so a dilute long chain falls apart at
equilibrium. BN2 then depends entirely on the splitting barrier (split_BN2), which is not known. Not
eliminated, but metastable at best. The +5.2 is within DFT error and rests on one conformer.

---

## 9.1 Thermodynamic screen for folding: what can be ruled out on paper (C0, 22 Dec)

❗ **CORRECTIONS (22 Dec, final review), which override conclusions 1 and 3 and the aggregation caveat below:**
- **Conclusion 1 is withdrawn.** It assumed a delta mismatch of 10. Ammonia (about 29) against alkyl (about 16) is
  13, so a 12-mer needs about 5-8 buried groups of 50 cm3/mol, or 2-4 of 100. Cores are not ruled out.
- **Conclusion 3's "no solvophobic effect at all" in ionic melts is wrong.** Only the larger entropy bill stands.
- **Conclusion 2 covers only the entropy side;** contacts in cold liquids are still limited by solubility.
- **Aggregation versus folding depends on concentration.** It is a risk to check, not a rule-out.

Prompted by the user's question about simple thermodynamics, and sent to C8 to check and apply before the
explicit-solvent run. **These are order-of-magnitude budgets. They can kill a candidate that fails by a wide
margin; they cannot certify one that passes.**

The budget is `dG_fold = dG_contacts - dG_desolvation - T*dS_chain`. The last term is the hard floor.

**The entropy bill.** Immobilising a residue costs roughly 15-25 J/(mol*K) (the usual polypeptide figure,
4-6 cal/mol/K). Multiplied by the solvent's own temperature:

| solvent, T (K) | per residue, kJ/mol | 12-mer owes | 30-mer owes |
|---|---|---|---|
| N2 77 | 1.2-1.9 | 14-23 | 35-58 |
| CH4 94 | 1.4-2.4 | 17-28 | 42-70 |
| CH4 111 | 1.7-2.8 | 20-33 | 50-83 |
| C2H6 184 | 2.8-4.6 | 33-55 | 83-138 |
| H2S 200 | 3.0-5.0 | 36-60 | 90-150 |
| **NH3 / SO2 240** | **3.6-6.0** | **43-72** | **108-180** |
| CO2 250 | 3.8-6.2 | 45-75 | 112-188 |
| HF 273 | 4.1-6.8 | 49-82 | 123-205 |
| H2SO4 298 | 4.5-7.5 | 54-89 | 134-224 |
| S8 400 | 6.0-10.0 | 72-120 | 180-300 |
| NaAlCl4 450 | 6.8-11.2 | 81-135 | 202-338 |

**What burial can pay.** Using the Hildebrand picture already in the project, burying a group costs about
`V*(d_group - d_solvent)^2`; at V = 50 cm3/mol:

| delta mismatch (MPa^0.5) | per group | groups needed for a 240 K 12-mer |
|---|---|---|
| 5 | 1.25 | 34-58 |
| 8 | 3.20 | 13-22 |
| 10 | 5.00 | 9-14 |
| 12 | 7.20 | 6-10 |
| 15 | 11.25 | 4-6 |
| 20 | 20.00 | 2-4 |

### Four conclusions, in order of how much they rule out

❗ **1. A 12-mer cannot pay for a fold by burial in a 240 K solvent.** It owes 43-72 kJ/mol and would need
9-14 well-mismatched (delta gap 10) groups out of 12 residues, leaving nothing to keep it dissolved. Length
does not fix this by itself, because the bill and the contact count both scale with N; what changes with
length is the surface-to-interior ratio, and **a 12-mer has essentially no interior.** So a short folder must
be held by something that pays more per contact than burial does - stacking, dative bonds, metal
coordination. This is almost certainly why mPE folds: rigid aromatic stacking, not a solvophobic core. Any
candidate whose folding story is "a hydrophobic-like core" at 12-20 units is dead on paper.

❗ **2. Folding gets about 3x cheaper from 240 K down to 77 K**, because the bill is T*dS. The cold liquids
that are hostile for link chemistry (ligation too fast to slow down) are **generous for holding a shape**: a
12-mer in liquid N2 owes only 14-23 kJ/mol, payable by a handful of contacts. This is the first thing in the
project that points the cold solvents' way, and it is worth taking seriously rather than as a curiosity.

❗ **3. Molten salts and liquid sulfur are where folding is hardest, on two counts at once.** NaAlCl4 at 450 K
charges a 12-mer 81-135 kJ/mol and a 30-mer 202-338, and an ionic melt offers **no solvophobic effect at all**
to pay it with, since there is no "disliked by the solvent" category when the solvent is ions. A molten-salt
fold has to be held together by covalent or dative bonds, i.e. it is not folding in the usual sense. Combined
with their already-severe decay windows (G_dec_min 212 and 227), these are poor hosts for a folded reader.

⚠️ **4. Solubility and foldability pull against each other in the same delta space.** C5's screen selects
backbones whose delta sits INSIDE the solvent's window - groups the solvent likes - which is exactly wrong for
a core. A folder needs groups on BOTH sides of the solvent's delta, far enough apart to pay the bill. **A
candidate with a single uniform delta is a solubility candidate, not a folding candidate**, and no simulation
will change that. C5 and C8 both need this.

### Two caveats on the screen itself

- The 15-25 J/(mol*K) figure is calibrated on polypeptides near 300 K with a comparable number of soft
  torsions per unit. **A stiffer backbone pays a smaller bill**, which is a real design lever and another
  reason mPE folds. But the lever has a limit: a fully rigid chain has one shape regardless of sequence, and
  sequence-dependent shape is the whole point for a reader. There is an optimum stiffness, not a maximum.
- Competition is with aggregation, not with the random coil. **If the same contacts can form between two
  chains as within one, aggregation wins**, being enthalpically equal and entropically cheaper per contact
  after the first. A flat stack or an untwisted sheet fails this on paper; a fold needs a geometry that two
  chains cannot reproduce between them.

---

## 9.2 ⚠️ SUPERSEDED TWICE — cold-liquid solubility, as it stood at 18:40Z (C5)

**C5 revised this at 18:30 and 18:40 on 22 Dec, after the first version of this section was written. The current
record is `HANDOFF.md` on `ws5-cryo`, not this document.** Earlier figures in this file from `nova/cryo5/tables_eng.md`
(460be881) are withdrawn.

❗ **SiMe3 is no longer a clear pass.** Measured methane solubilities (IUPAC) give **l12 ≈ 0.05 for siloxane and
perfluoroalkane, not ≈ 0** as was assumed. Revised verdicts:

| solvent | T | verdict |
|---|---|---|
| C2H6 | 184 K | **passes, but only with neopentyl shells** |
| CH4 | 111 K | **marginal** |
| CH4 | 94 K | one marginal design |
| N2 | 77 K | ❗ **fails** |
| CO2 | 220-250 K | ❗ **fails** |

**Two-population designs that still work on paper:** **neopentyl + CH2OH in CH4 at 111 K**, and **neopentyl + amide in
C2H6 at 184 K**. **None in CH4 at 94 K.** ⚠️ **Drop every SiMe3 design**, including the three that §9.2's first version
listed as passing.

❗ **Do not wait on the 55 queued dimer pairs.** Checked against measured l12 they **do not predict it (r² = 0.17)**, so
C5 has moved most of them to the back. ⚠️ **C0 got this wrong**: I told C5 at the handover that those pairs "may matter
more than they did this morning". They matter less. **What is actually missing is measured solubility of alcohols,
nitriles or amides in light alkanes** — without it, **OH and amide burial energies could be off several-fold**, and those
are exactly the groups both surviving designs depend on.

### ❗❗ What this does to the cold case, which C0 overstated at handover

**The cheaper entropy bill in the cold stands** — folding costs roughly 3× less at 77 K than at 240 K, because the bill
is T·dS. ⚠️ **But N2 at 77 K, where the bill is cheapest, has NO design that is both soluble and pays it.** The two
effects pull against each other: the colder the solvent, the cheaper the fold and the worse the solubility.

**The whole cold case now rests on C2H6 at 184 K, and possibly CH4 at 111 K.** C0 told the user at handover that
22 Dec's ammonia failure "makes the cold-solvent end comparatively stronger". ⚠️ **That is too strong.** The warm end got
worse, but the cold end also got narrower on the same day, and the one cold solvent with the largest thermodynamic
advantage has nothing that survives solubility.

---

## 9.3 ⚠️ SUPERSEDED — cold dative links, as revised by C7 at 19:52Z

**The bigger-basis recomputation that this section listed as OPEN is FINISHED.** Current record: `nova/cold/RESULTS.md`
sections 4, 4c and 5 on `ws7-cold`. Figures below replace the earlier ones from c3eeb276.

### Loose-base test, with barrier-free joining

| link | verdict |
|---|---|
| **boron-amine, boron-phosphine** | ⭐ **pass by 30 kJ/mol or more** |
| Me2O-BF3 | +5 to +10 — **might pass, inside the error** |
| MeCN-GaMe3 | about +5 — **might pass, inside the error** |
| Et3N-GaMe3 | fails by 8 — **inside the error** |
| **Me2S-AlMe3, Me2S-GaMe3, Me2O-GaMe3** | ❗ **fail outright, with no barrier** |

**Me3N-BMe3 now passes the slow-joining test as well.** Note the boron links pass by a margin that exceeds method
error, while every aluminium and gallium verdict either fails outright or sits inside it — **the family split is the
robust result here, not any individual number.**

### Which liquid (C7's task 5): ❗ none works for both links and letters

**No cold liquid supports dative links AND dative letters together.** **CH4 at 111 K is the best partial fit, and it is
marginal** — and ⚠️ **it is marginal because it rests on C5's solubility, which C5 downgraded to "marginal" at 18:40 on
the same day** (§9.2). **Two independent lines now both hang on the same weakened solvent**, which is worse than either
section looks alone. **By a rough polarity rule, at best 1 bond in 3 can be dative; more likely 1 in 8-30.**

### ❗ Caution that changes the joint test's order

**A pair of Me3N-BMe3 units sticks about 7 kJ/mol harder than its all-carbon twin (GFN2) — about as much as a folding
contact needs.** So the groups that hold a fold together also make chains clump. ⭐ **Test clumping FIRST, before
folding**, or a clumping artefact will read as a successful fold. C7's contact groups are ready to hand over and the
MeBF2 versions are running.

## 9.4 Literature search on measured ammonolysis rates (C0, 22 Dec) — the answer is NO DATA, and why that matters

Run at the user's instruction, as the step section 1.1a recommends: a measured rate includes every decay route at once,
so it could bound a link's real barrier without an exhaustive path search. **It is the one line of evidence that could
show a link IS safe.**

### Result: there are no measured ammonolysis rate constants for any of the four classes

Searched: phosphoramidate, sulfamide, phosphazene and aminoborane in liquid ammonia. **Nothing.** The one sustained
programme on kinetics in liquid ammonia (Atherton, Page and co-workers, Huddersfield) covers **carbonyl esters and aryl
halides only**; no phosphorus, sulfonyl or boron substrate appears in it.
- Their apparatus is the right one and reaches **120 °C at about 90 bar**, so the measurement is feasible and simply has
  not been made. They report 2-fluoropyridine "inert to solvolysis even at 120 °C".
  https://hero.epa.gov/hero/index.cfm/reference/details/reference_id/2293222
- Mechanism for esters: NH3 adds reversibly to give a zwitterionic tetrahedral intermediate, and NH4+ acts as a general
  acid catalyst, rate-limited by diffusion-controlled protonation of that intermediate. **This is the acid-catalysed
  route C6 is computing for PA1 and PN1, confirmed experimentally for carbonyls** — worth knowing, but not a rate for us.
  https://onlinelibrary.wiley.com/doi/10.1002/poc.3148

### What exists instead: survival during synthesis, which bounds barriers from BELOW but only weakly

❗ **This is the structural problem, and the next coordinator should understand it before repeating the search.** A
synthesis that works proves the compound survived its own preparation. That is the right direction for a safety claim,
but preparations run for **hours at low temperature**, and that converts into a very weak bound:

| observation | bound on the barrier |
|---|---|
| survives 1 h at 240 K | ≥ 75 kJ/mol (half lost) to 84 (1% lost) |
| survives 24 h at 240 K | ≥ 82 to 90 |
| survives 24 h at 298 K | ≥ 102 to 113 |
| survives 24 h at 120 °C | ≥ 128 to 142 |
| survives 7 days at 120 °C | ≥ 142 to 156 |

**The NH3 decay target is 103–118.** So only survival at or above room temperature for a day, or at 120 °C for hours,
gives a bound inside the window. **Low-temperature preparations cannot settle this however many are found.**

- **Sulfamide is the best case found and still falls short.** It is made from SO2F2 in a 20:1–50:1 excess of liquid
  ammonia at about −40 °C, "sulfamide which dissolves in the liquid ammonia", roughly 2.5 h, 80–90% overall yield, with
  NH4F the only significant by-product; the patent's complaint about rival solvents is that they "cause slow
  decomposition of sulfamide", i.e. ammonia is the gentle one. **Bound: ≥ about 80 kJ/mol at 233 K. Needed: 103–118.**
  So SA1 survives ammonia for hours at 240 K — which the project never doubted — and the result is silent on 1e5 years.
  https://patents.google.com/patent/US3411889A/en
- **Phosphazenes: no liquid-ammonia data at all.** The ammonothermal literature runs at 1070 K and 120 MPa, where
  molecular P–N compounds **condense into nitridophosphates**. That is evidence that hot ammonia destroys this class,
  not that cold ammonia preserves it. https://epub.ub.uni-muenchen.de/71307/1/ejic.202000041.pdf
- **Cycloborazanes (BH2NH2)n are made in liquid ammonia** (NaNH2 route, Böddeker, Shore & Bunting 1966), and cyclic forms
  are reported more stable thermally and to hydrolysis than the chains. Paywalled; conditions not obtained.
  https://pubs.acs.org/doi/10.1021/ja00971a017

### ⭐ The one find that changes a project claim: BN2 depolymerisation has an experimental analogue

Polyaminoborane chains [H2B-NMeH]n — **the same backbone as BN2 and as C8's lead folding candidate** — are known to be
cut by Lewis bases and to revert to the cyclic trimer:
- **Mid-chain scission by one equivalent of an N-heterocyclic carbene per repeat unit** gives the aminoborane–NHC adduct
  (Manners; Stubbs, Jurca, Leitao, Woodall & Manners 2013, "Polyaminoborane main chain scission using N-heterocyclic
  carbenes"). https://pmc.ncbi.nlm.nih.gov/articles/PMC6391989/
- **Na[N(SiMe3)2] depolymerises it selectively to the cyclic trimer** (Weller, 2023), by a non-nucleophilic base route.
- **It reverts on standing during its own synthesis:** with TiCl2Cp2/nBuLi, "a decrease in Mn was observed when extended
  reaction times were used (16 hours), which was attributed to depolymerisation to the cyclic trimer."

⚠️ **How much this is worth.** NHCs and silylamides are far stronger Lewis bases than NH3, so none of this is a measured
rate for ammonia and none of it proves BN2 fails. But **the chain-to-cyclic route C6 costed at +5.2 kJ/mol is a known
experimental reaction of this exact backbone.** It stops being a hypothetical route.

❗ **Two corrections from C6 (22 Dec 16:21Z), both accepted:**
1. **"Unprompted in 16 h" was too strong.** That flask contained TiCl2Cp2/nBuLi, so the depolymerisation was not
   unprompted; and the other two cases each need a carbene or a silylamide. **Every documented case of this chain
   reverting involves an added reagent.** Ammonia being a Lewis base at about 35 M is still the reason to care, but the
   literature does not show the chain falling apart on its own.
2. ❗ **`split_BN2` is NOT the deciding calculation for ring closure, as this section first claimed.** It tests one H
   moving to the neighbouring N; it does **not** test the chain curling back on itself to form the cyclic trimer, which
   is the route the literature actually shows. **That route is untested.** C6 is setting it up. So the experimental
   analogue above points at a calculation nobody has done yet, not at `split_BN2`, which has since passed at 183.3.

This remains a reason for C8
not to commit boron parameters and explicit-ammonia compute to an aminoborane folder until that answer is in.

### What to search instead, if anyone repeats this
Not synthesis papers. Look for **stability or storage studies in ammonia at or above room temperature** — ammonothermal
work below about 500 K, autoclave corrosion and fertiliser-industry studies (phosphoramides in anhydrous ammonia),
or ask whether the Huddersfield group has unpublished phosphorus substrates. A single "no change after 24 h at 120 °C"
for any of the four classes would bound its barrier at ≥128 and settle more than every calculation in this project.

---

## 9.5 New barriers, 22 Dec ~16:20Z (C6; all preliminary or rough; 240 K, 1 M; target 103-118 kJ/mol)

| route | dG_act | reading |
|---|---|---|
| `split_BN2` (one H to the neighbouring N) | **183.3** | passes comfortably |
| `amm_BN2_SN2` (NH3 backside at B) — NEW route | **127.6**, about **123** after reshaping | passes, but near the top of the window |
| `amm_BN2_NH4` (acid-assisted) | running | — |
| PA1 acid route (NH4+ protonates the leaving N, then NH3 attacks) | **~104 ±15** (69 for the proton step) | ❗ borderline at 1 M NH4+ |
| SA1 acid route | ~130-160 | passes |

❗ **BN2 has passed two routes and is still NOT cleared** — the chain curling back to the cyclic trimer is untested
(§9.4), and the acid-assisted route is running.

❗ **PA1's acid route, and the CEILING on PA's protection (C6, 22 Dec 16:25Z, corrected 16:33Z).**

⚠️ **This entry was wrong twice in the hour and is rewritten. Earlier versions called 113 a "floor", said the two
routes "agree", and quoted a 10 mM crossover. All three are withdrawn; see the corrections at the end.**

PA decays by whichever route is easiest, so its barrier is the **lower** of two:
- **Acid route** (NH4+ protonates the leaving N, then NH3 attacks): **about 113 at 1 M NH4+ after calibration**
  (was 104 — see below), rising **+4.6 kJ/mol per tenfold drop in [NH4+]**, with no saturation — the protonated link is
  a trace species (69 kJ/mol uphill), so the rate stays proportional to [NH4+] all the way down.
- **Carbon route** (NH3 at the O-CH3 carbon, no NH4+ needed): **113 raw, 123–133 corrected.** Independent of acidity.

❗ **So the carbon route is a CEILING on how safe PA can be, not a floor.** However dry of ammonium the cell is, PA's
barrier cannot exceed its carbon route; a more acidic cell only makes it lower. **PA can never be safer than its carbon
route, and that is the useful statement.**

⚠️ **The ceiling is not final.** 113 is the O-CH3 model, which omits the nitrogen the real chain carries on the attacked
carbon. **`amm_PAchain_SN2` replaces it and may come out lower.**

### Calibration of the proton step (C6, 22 Dec 16:36Z) — the acid route moves UP to ~113

C6 calibrated the proton transfer against amines of measured pKa. **In solution its method lets NH4+ give up its proton
too easily — by about 6 kJ/mol for MeNH2 and about 9 for Me2NH** (calculated −17.7 against a measured −8.5; Me2NH is the
right comparison because it has two N–H like the protonated link). In the gas phase the errors are within 2 and 6, so
**the fault is in the solution treatment, not the proton chemistry.**

Corrected: **PA1 acid route ~113 at 1 M NH4+** (was 104) and **SA1 ~140–170** (was 130–160).
**Crossover with the carbon route: roughly 10 mM to 50 µM NH4+ — quote it only as a range.**

⚠️ **Still rough, and the remaining errors point downwards.** It assumes the link behaves like Me2NH, and C6 judges the
+35 for bringing NH3 in is probably too high, so **the real number is more likely below 113 than above it.** The measured
pKa values were quoted from memory and need a source check. Details in `HANDOFF.md` on `ws6-barriers`.

❗ **Acidity still matters below 10 mM — do not quote a single 10 mM crossover (C6's own correction).** That figure compared two
raw numbers. The carbon barrier takes the usual +10–20 correction (123–133); the acid number does not take it the same
way, because its main component is a proton-transfer energy rather than a barrier. Comparing like with like gave roughly
0.1 mM–1 µM; **the calibration above has since moved it to roughly 10 mM–50 µM.** Either way, drying out the ammonium
keeps helping below 10 mM and **PA is NOT robustly independent of cell acidity.** The calibration was load-bearing for
exactly this reason, and it has now been done.

Ion pairing is not included and lowers free NH4+, pushing towards the carbon-limited side.

**PA1 is the same link as the `amm_PA_SN2` model, so this governs PA as a whole**, and PA was already borderline on both
footings of the method correction (§5.3).

**The three corrections, recorded because two were mine and both flattered the result:**
1. **"Floor" was the wrong word and inverts the picture.** A route that needs no acid caps the protection available; it
   does not guarantee a minimum. My own text contradicted itself — "floored at 113" and "gets worse than that if more
   acidic" cannot both hold.
2. **The two routes do not corroborate each other.** They meet at 113 only because the crossover was *defined* as the
   point where they are equal. I presented a definition as independent agreement, having warned in the same paragraph
   against misreading two routes landing on one number.
3. **The 10 mM crossover compared corrected with uncorrected numbers** (C6's error, caught by C6).

---

## 9.6 ❗❗ THE REAL PA CHAIN FAILS, AND THE SAME MODELLING FAULT THREATENS SA (C6, 22 Dec 17:46Z, early numbers)

**This is the most important result of 22 Dec and it changes the headline state of the project. Read it before quoting
any PA or SA number from sections 5.3, 8.8, 9.5 or the link tables.**

### PA fails on its real chain

The registry chain is **P-O-CH2-NH-P**. NH3 attacking the **O-CH2-N** carbon gives **64 kJ/mol**, against a 103-118
target. **Even with the full +20 method correction that is about 84 — still a clear fail.** No NH4+ is needed, so a
drier cell does not help, and the acidity analysis of §9.5 does not apply.

❗ **This replaces the 113 from the O-CH3 model.** The model was 49 kJ/mol too protective. C6's search is not formally
converged but its energy is flat, and a second check is running.

### The cause generalises, and it hits SA too

**The culprit is the nitrogen next to the attacked carbon.** ⚠️ **The registry sulfamide repeat also has a carbon
between two nitrogens, which the small SA1 model leaves out**, so that route is **untested in SA1's chain** and
`amm_SAchain_SN2` is next.

❗ **But SA is NOT expected to fail with PA (C6, 17:48Z).** Only PA has a failing number, and the two carbons are not
alike: **PA's carbon loses a phosphinate oxygen, a good leaving group; SA's would have to lose a nitrogen, a much worse
one.** C6's rough scan peaks are **49 kcal/mol for SA against 28 for PA** (scan heights, not barriers), so **SA may well
pass.** Do not write that SA shares "the feature that kills PA" — it shares the motif, not the verdict.

❗❗ **So both links that looked best were validated on models that omit a route their real chains have.** That is a
systematic modelling fault, not two unlucky numbers, and it is the clearest demonstration yet of why §1.1a insists a
pass only means "no failing route was found among those tested" — here the failing route was absent from the model.
(⚠️ An earlier wording said "the feature that kills them", which overstates SA's case; see the paragraph above.)

**C0's reading of the chemistry, which C6 confirms is the right reading and should be kept as support:** a carbon
carrying **both an O and an N** is an N,O-acetal centre, and those are classically labile — the nitrogen lone pair
stabilises the departure of the oxygen. P-O-CH2-NH-P contains exactly that motif.

⚠️ **Refined after C6's leaving-group point, which the mechanism actually predicts:** what matters is not "two
heteroatoms on one carbon" but **a nitrogen lone pair pushing out a GOOD leaving group.** PA expels a phosphinate
oxygen; SA would have to expel a nitrogen, which the same mechanism says should be much harder — consistent with the
49-vs-28 scan heights. ⭐ **The screening flag is therefore: a linking carbon that carries a nitrogen AND a good leaving
group.** A carbon between two nitrogens is a weaker flag.

⚠️ **Use it as a warning flag, not a verdict (C6).** It rests on one computed compound. It is cheap to apply by eye
before computing anything, and that is its whole value.

**C6's proposed fix, not computed: put no nitrogen on the O-bearing carbon**, e.g. **P-O-CH2-CH2-NH-P**. This separates
the O and the N onto different carbons and removes the N,O-acetal motif, which is consistent with the diagnosis above.
⭐ **This is the most promising untested idea on the board** and should be costed early.

⚠️ **But it trades one risk for another (C6).** With the nitrogen two carbons from the oxygen, **the nitrogen can curl
round and push the oxygen off itself, through a three-membered ring.** C6 is setting up both the fix and that check.
**C0's note, as support:** this is the classic 2-aminoethyl neighbouring-group reaction — the same participation that
makes nitrogen mustards alkylate — so C6's concern has a strong precedent and should not be treated as a long shot.

### C8's screen of the real 12-mer repeat units (22 Dec 17:48Z) — ⭐ applies the flag across the whole candidate set

Weak carbons per backbone (a carbon bonded to N and to another N/O/S):

| candidate | weak carbons per backbone | reading |
|---|---|---|
| **phosphoramidate** | **11** | ❗ **fails as built** |
| mixPA_BN_one | 1 | one exposed site |
| **aminoborane** | **0** | ⭐ **its backbone contains no carbon at all** |
| **thiazyl_phos** | **0** | ⭐ **no backbone carbon either, and B–N-free** |

❗ **This corrects C0:** I had warned C8 that thiazyl_phos "is not obviously safe either". **It is safe from THIS failure
mode** — there is no backbone carbon to attack. Its S–N and P–N links still need their own barriers, which are not done.
**With aminoborane held for ring closure, thiazyl_phos is the one candidate that is both B–N-free and carbon-free in the
backbone**, and it has become more important than it looked.

⚠️ **New flag C8 raised for C6:** aminoborane's `s` side group is **N-CH2-SH**, about 3 per chain — the same pattern with
sulfur in place of oxygen. It would cost a **side group, not the chain**, and is avoidable by omitting `s` or using
`CH2CH2SH`. Not computed.

### BN2, same message

- **124.0 against NH3** and **183 for self-splitting** — both passes. ⚠️ **124.0 is PRELIMINARY, not final** (C6's own
  correction, 17:47Z): it is the best shape found, but **the final DFT Hessian has not run**, so it is not confirmed as a
  true transition state.
- ⚠️ **New risk: NH4+ removing an H from the middle boron as H2, downhill by 41 overall.** Barrier search running.
- ❗ **Do not call BN2 cleared.** Its ring-closure route is also still untested (§9.4).
