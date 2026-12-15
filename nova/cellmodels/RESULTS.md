# Cell-level models (container 0, 14 Dec): A3, A4, A6, A8 of CELL_GUIDELINES
These are cheap models run with rough inputs. Their job is to show which chemistry numbers matter and what they must be, not to give final values.

## A6 + A8: copy speed vs link decay vs reader error (copycycle.py, table in copycycle.json)
Model:
- Processive copying, one catalysed ligation per letter; strand breaks at L·k_dec.
- Copies per strand lifetime: R0 = k_lig/(L² k_dec). Error per letter: e = 3·exp(-ddG/RT), no proofreading.
- Survival condition: ln R0 > eL. Target: 10 % of copies carry an error.
- Copying must fit 1e3 generations inside a 1e5-yr climate window. Activated monomer at 0.01 M.

Results:
- **Each link must last about 1.4 × L × (copy time).** This holds at any temperature: a link must outlive roughly L copy cycles. At 1e4 letters and a 100-yr copy that means 1.5e6 yr; at a 1-day copy, about 40 yr.
- **Barriers needed in NH3, 240 K, L = 1e4:**
  - catalysed ligation ≤ 74 kJ/mol;
  - link decay ≥ 122 kJ/mol for a 100-yr copy, or about 101 kJ/mol for a 1-day copy;
  - reader ddG ≥ 25 kJ/mol;
  - drive per link ≥ 38 kJ/mol.
  Splitting the genome into 1e3-letter pieces lowers these to ddG 21 and drive 29.
- **The drive floor (A8) equals RT(2 ln L + eL + ln 2).** It grows with the length of each piece, not the whole genome. Over 1e3 → 1e5 letters it rises from 29 to 47 kJ/mol at 240 K. Against container 4's currency window of -25 to -60 kJ/mol, only the stronger currencies work unless the genome is split into pieces.
- **Cold liquids need nearly barrierless link formation.** Maximum ligation barrier for L = 1e4: N2 77 K 23, CH4 111 K 34, C2H6 184 K 57 kJ/mol. The link must still resist decay by about 15 kJ/mol more than that (38, 56, 93). At 77 K the whole working window is 23-38 kJ/mol. That is coordination or charge-transfer bond strength, not covalent. A covalent nova chain in liquid N2 or CH4 cannot copy itself within a climate window unless a catalyst brings ligation barriers down to about 20-35 kJ/mol.
- **Reader accuracy:** ddG needed is 21-25 kJ/mol at 240 K. Container 3's ideal window (ddG ≥ 18) is a little low for 1e4 letters without proofreading. Either the genome is split into pieces or there is some proofreading.

## A4: property constancy of the carrier (constancy.py; input: container 5 SMD solvation of letters and monomers)
| solvent | worst single-letter swap | letter pairs within 1 RT |
|---|---|---|
| N2 77 K | 23 RT | p/s |
| CH4 111 K | 19 RT | a/p |
| C2H6 184 K | 12 RT | a/p, a/s |
| CO2 250 K | 8 RT | a/p, a/s, p/s |
| NH3 240 K | 18 RT | none |
| S8 400 K | 9 RT | a/s |

- The imidazole letter (b) causes most of the spread everywhere.
- The backbone's solvation per unit (-7 to -35 kJ/mol) does not outweigh it.
- A single a↔b swap changes partition or interface binding by e^8 to e^23, so with the a/p/b/s set the carrier fails A4 in every solvent tested. Colder is worse, because RT is smaller.
- **Design consequence:** the carrier and the protein need different letter sets.
  - The protein keeps the spread set.
  - The carrier needs letters with matched solvation but different shape or binding. Candidates exist in apolar liquids (a/p/s in CO2; a/p in CH4 and C2H6). None exist in NH3 from this set, so NH3 carrier letters must be redesigned.
- Caveats: SMD is a 298 K parameterisation (unreliable at 77-111 K), additivity is assumed, and solvation stands in for all physical properties.

## A3: autocatalytic closure (raf.py, raf.json)
Setup: a polymer model with alphabet 2 or 4, length ≤ n (up to 25k reactions), food = length ≤ 2 and random catalysis. Results:
- **A self-sustaining set appears (with 50 % probability) once each molecule catalyses about 1.1-1.9 of the network's reactions on average.**
  - This holds for both alphabets.
  - It is slightly higher (1.5-1.9) when only the longest molecules can catalyse.
  - The very small A = 4, n ≤ 5 cases are artifacts of the food set being a large fraction of the network.
- Per (molecule, reaction) pair, the probability needed falls as 1/R (5e-5 at 25k reactions).
- Real proteins are specific: random sequences with any given function are about 1e-11 (Keefe & Szostak 2001, binding).
- **So the nova cycle cannot rely on random catalysis.** Closure must come from a small set of catalysts coded in the carrier, one per core reaction.


A = 4 with n = 7 (124k reactions) gives 1.3-1.5, which confirms the result.

## Explicit nova network (network.py): what must the carrier encode?
Each core reaction has a named catalyst. The model then runs a self-sustaining-set (RAF) test, plus single-protein knockouts that check whether self-copying and self-translation survive.
| scenario | proteins | essential | genome letters (60/100/200-residue proteins) |
|---|---|---|---|
| S1 activated monomers supplied | 8 | 6 (copier, translator, 4 code enzymes) | 1,040 / 1,680 / 3,280 |
| S2 monomers supplied, cell activates them, compartment | 12 | 8 | 1,520 / 2,480 / 4,880 |
| S3 makes own monomers, multi-substrate enzymes, 8 protein letters | 18 | 14 | 2,320 / 3,760 / 7,360 |
| S4 same, one enzyme per step | 79 | 55 | 9,640 / 15,960 / 31,760 |
- **Genomes of about 1-8k letters** are enough if the enzymes accept several substrates. The code enzymes are the exception and must stay specific.
- Making every enzyme specific multiplies the genome by about 4. That is the single biggest lever on genome size and on the demands in the A6 section above.
- A self-sustaining set exists in every scenario, but only once a working copier and a working translator are present together. The origin problem is that pair, not the whole cell.
- **Translation is the looser constraint.** The reader needs only 10-12 kJ/mol ddG for at least 50 % of proteins to work, against 21-26 kJ/mol for carrier copying. Copying fidelity sets the limit.
- **Chirality (A10):** if a backbone atom is stereogenic, the copier must also pick the right configuration at every link, with 18-28 kJ/mol selectivity (L = 1e3-1e5), on top of picking the right letter.
  - Phosphoramidate P(O)(OR)(N)C is stereogenic.
  - B-N (BH2), sulfamide (SO2) and symmetric phosphazene (PMe2) are not.
  - **This is a real point in favour of the achiral backbones.**

## Keeping up with climate change (adapt.py): the user's replication criterion made quantitative
- An adaptive mutation takes (2/s)·ln(2N) generations to sweep through a population: about 300-5,700 generations.
- Requiring 10 sweeps per climate shift (1e3-1e5 yr), **the generation time must be ≤ 0.02-30 yr** (about a week to a few decades).
- For the S3 genome this means:
  - NH3 240 K: ligation barrier ≤ 59-74 kJ/mol and **link decay barrier ≥ 103-118 kJ/mol**.
  - C2H6 184 K: ligation ≤ 45-57 and decay ≥ 78-90 kJ/mol.
  - N2 77 K: ligation ≤ 18-23 and decay ≥ 32-37 kJ/mol.
- The ammonolysis barriers now running (container 0) are judged against the NH3 decay target, not the earlier ~95 kJ/mol estimate.

## A4 fix: carrier letter sets matched in solvation (letters.py, pick.py, pick.json; 20 new side groups, B3LYP/def2-SVP SMD)
Search: four letters from four different reader classes (soft donor / N donor / O donor / no donor), with the smallest solvation spread.
| solvent | best set | spread | old a/p/b/s set |
|---|---|---|---|
| NH3 240 K | trimethylphosphine (or dimethyl selenide), trimethylamine, dimethyl ether, t-butyl | 2.3 RT | 18 RT |
| CO2 250 K | dimethyl sulfide, nitrile (or amine), furan, isobutyl | 0.7 RT | 8 RT |
| C2H6 184 K | same set | 1.1 RT | 12 RT |
| CH4 111 K | same set | 1.7 RT | 19 RT |
| S8 400 K | dimethyl sulfide, furan, amine, isobutyl | 1.3 RT | 9 RT |
| N2 77 K | dimethyl sulfide, furan, amine, isobutyl | 3.0 RT | 23 RT |
- Property constancy improves by a factor of e^7 to e^20 per letter swap. In the apolar liquids a near-ideal carrier alphabet exists (≤ about 1 RT). NH3 reaches 2.3 RT, and nothing gets N2 below 3 RT.
- The letters are told apart by hard/soft character, not polarity: soft S/P/Se suit Cu(I), N donors Zn, O donors Mg/Ca, and the no-donor letter is read by its absence.
- **Real-life risk in NH3:** at 35 M, NH3 is itself a strong N donor. Ether O and trimethylamine may never displace it from Zn or Mg, so the readout discrimination could collapse. Container 3 should test these letters (readout2 or the NH3 readout) before they are adopted.
- Caveat: SMD at 77-111 K is outside its parameter range.

## Proofreading trade-off (proofread.py)
- One kinetic-proofreading stage halves the reader ddG needed: NH3 240 K, L = 2-16k drops from 22-26 to 11-13 kJ/mol.
- It costs an extra activated monomer per letter, so the total drive per link rises from 32-40 to 48-58 kJ/mol. Two stages: 8-9 kJ/mol ddG, 56-67 kJ/mol drive.
- **Design choice:** strong readers with a modest currency, or weak readers with a strong currency (the top of container 4's -25 to -60 window).

## Letter screen round 2 (32 candidates, 14 Dec late)
B3LYP/def2-SVP SMD on GFN2 geometries. Me2PEt failed (worker died); Me3P already covers phosphines.
Best 4-class sets (spread of solvation free energy, in RT at that solvent's T):
- NH3 240 K: Me2S, MeOtBu, cyclopentyl, Me2NEt = 0.3 RT (-8.7, -8.3, -8.2, -8.9 kJ/mol). Was 2.3 RT.
- S8 400 K: MeOtBu, Me3N, MeSCN, isobutyl = 0.2 RT
- CO2 0.7, C2H6 1.1, CH4 1.6, N2 2.0 RT (N2 was 3.0)
Caveats: 0.7 kJ/mol spread is far below SMD error (2-4 kJ/mol), and picking the best 4 of 32 by
spread flatters the result. Realistic spread is about 1-2 RT. Free-letter solvation only, not in a chain.
Conclusion: letter property constancy is achievable in NH3, CO2, alkanes and S8. It is no longer a limiting factor; N2 is still the worst.

## Combined read of all containers (15 Dec ~00:40 UTC)
Polymer solubility from container 5's backbone 4-mer cohesion (GFN-FF clusters, its E_coh fit; Vm = 1.817 V_vdW).
Flory-Huggins chi = Vs[(d1-d2)^2 + 2 l12 d1 d2]/RT; long chains dissolve only if chi < 0.5.
- Solubility-parameter match alone (l12 = 0) is good in CH4, C2H6 and CO2 (chi 0.01-0.24 for all 4 backbones).
  It is borderline in N2 (0.05-0.56). In molten S8 (delta 25.6) it is hopeless: chi 4.8-7.0.
- With container 5's l12 values, chi is 0.6-2.8 in CH4/C2H6 and 0.25-1.5 in CO2. Those l12 values were fitted
  to single solubility points (CO2(s), benzene) with assumed T, so whether long chains dissolve in the cryo
  liquids depends almost entirely on an uncertain fudge factor. Pinning l12 needs more measured solubility points.
- Regular-solution theory fails for NH3 (H-bonding). SMD shows NH3 solvating every backbone monomer most strongly:
  -23 to -40 kJ/mol, against -17 to -25 in the cryo liquids and -10 to -22 in S8.
Link survival (container 2): with literature leaving-group protonation, every N-link is strongly downhill in neat
  H2SO4/HF. H2S (200 K) and HCN (280 K) are the most benign protic media (all links +24 to +72). P=N is killed by
  CO2 (aza-Wittig -72) and SO2 (-129), and S=N by SO2 (-48). Phosphazene is the most robust link in protic media
  and the worst in oxide solvents.
Acid switch (container 4): anionic letters (acetate, thiolate, HS-, imidazole) are levelled, i.e. fully
  protonated, in HF/H2SO4, and neat H2S has no protonating agent.
Consequence: an S8-based nova needs an S-rich backbone (e.g. polysulfide-type), not these alkyl-substituted ones,
  even though S8 has the best letter set (0.2 RT).

## Solubility correction l12 pinned with measured data (15 Dec ~01:00 UTC)
Data used (verified):
- benzene, naphthalene and biphenyl in liquid C2H6 at 94 K: NASA JPL Titan report 2013, task 331 (Malaska & Hodyss);
- solid CO2 in N2 (77 K), CH4 (111 K) and C2H6 (184 K) at the normal boiling points (OSTI etde 6626667).
Regular solution with real dHfus/Tm. Fitted l12:
- aromatics in C2H6: 0.037, -0.011 and 0.023, mean about 0.02;
- CO2 in C2H6: 0.172; CO2 in CH4: 0.156; CO2 in N2: 0.020.
So CO2 overstates l12 for hydrocarbon-like solutes by about 0.15. Container 5's CH4 value (0.157) is a CO2 artefact,
and l12 of about 0.02 (0-0.04) suits alkyl-substituted backbones in CH4/C2H6. l12 is a pair property, so liquid CO2 as
solvent for alkyl solutes takes the CO2-alkane value of about 0.16. N2 stays unpinned: the CO2 point is not
representative, and N2 + alkanes is known to be poorly miscible.
chi with these values (l12 low/mid/high):
- CH4 111 K: 0.0-0.75, mid 0.33-0.40, so long chains probably dissolve.
- C2H6 184 K: mid 0.34-0.53, borderline.
- C2H6 94 K (Titan): 1.0-3.4, insoluble. Ethane's delta rises to 19.1 when cold.
- CO2 250 K: 1.5-1.7, insoluble.
- N2 77 K: 0.4-2.5, unknown, probably poor.

## Caution: the backbone delta values are an over-extended estimate
Container 5's E_coh fit (0.362 E_int + 23.5) was made on small liquids with E_coh 25-51 kJ/mol. It is applied to
4-mers at E_int 135-295, 3-6 times beyond the fitted range, and its intercept makes the 4-mer delta values (12.9-15.1)
hexane-like. Polar backbones (P=O, N-H, B-N) should sit higher: typical polar polymers are 19-23. With a proportional
extrapolation (E_coh ~ E_int) the 4-mer delta values become about 18-23.
Every chi verdict above depends on this:
- the S8 chi drops from 5-7 to about 0.3-1.4;
- the cryo verdicts get worse.
So "S8 is hopeless" is RETRACTED: it is unresolved. The real constraint for S8 is chemistry (amines and P(III) react
with S8; container 5's reactive MD tests this), and the narrow liquid window (388-432 K before S8 polymerises).
Fix: validate the delta method on polymers with known delta (PE ~16.5, PDMS ~15, PMMA ~19, nylon-6 ~22-28), or use
group contribution per repeat unit.

## Backbone delta validated on polymers (container 5, ws5-cryo 1cc2c5e; 15 Dec ~01:30)
Checked against PE, PDMS and PMMA (nylon-6 still running): the proportional fit gives rms 1.4 and is used. It reads polar
polymers 1.5-2 MPa^0.5 low. Backbone 4-mers come out at delta 18.9-24.1, so the true values are about 20-26.
chi recomputed with l12 from the measured-data fit above (CH4/C2H6 0.02, CO2 0.16, N2 0.05 guessed; NH3/S8 with l12 = 0):
  delta2 = 19:   CH4 1.5   C2H6(184K) 0.9   C2H6(94K) 0.9   CO2 2.2   N2 4.0    NH3* 1.3   S8 1.9
  delta2 = 21.5: CH4 2.9   C2H6(184K) 1.8   C2H6(94K) 1.3   CO2 2.9   N2 6.4    NH3* 0.7   S8 0.7
  delta2 = 24:   CH4 4.7   C2H6(184K) 3.1   C2H6(94K) 2.5   CO2 3.8   N2 9.5    NH3* 0.3   S8 0.1
  (* regular-solution theory is not valid for H-bonded NH3; shown for orientation only)
Conclusions:
- These polar backbones would not dissolve as long chains in ANY of the apolar cryogenic liquids (CH4, C2H6, N2, CO2).
- A cryogenic nova would need an apolar backbone (delta ~13-16: alkyl-, silicone- or alkylborane-like). Function would
  then have to come from side groups, which works against the polar link chemistry the other containers tested.
- Molten S8 is a good solubility-parameter match for backbones with delta >= 21. This REVERSES the first verdict;
  chemistry (S8 + amines/P(III)) and the 388-432 K window remain the real S8 limits.
- NH3 is probably a good match too, but the theory can't show it; SMD (-23 to -40 kJ/mol for monomers) agrees.

## Apolar backbones and melts (15 Dec, 06:15 UTC)
- C5 apolar backbones A1–A6, δ (proportional fit, PE/PDMS bias, ±1.5): A1 siloxane 17.5, A2 carbosilane 16.3, A3 polysilane 17.0, A4 polyolefin 17.7, A5 nBu-phosphazene 15.1, A6 polyphosphinoborane 17.5.
- χ<0.5: A5 in CH4 111 K (0.41), CH4 94 K (0.42), C2H6 184 K (0.34); A2 (0.39) and A3 (0.47) in C2H6 184 K only. Everything fails in N2 77 K (0.94–4.05), CO2 (1.6–1.9) and C2H6 94 K (0.9–1.6). χ error ±0.3–0.6, so these are marginal passes.
- Read: a cold-liquid cell is borderline possible in CH4 or warm C2H6 with a heavily alkylated phosphazene. Pure N2 is out for any long chain we tested.
- Melt screen (ws0-melt; GFN2, K2S5 on GFN1; 5 ps, qualitative): no backbone bond broke in NaAlCl4, NaAl2Cl7 or K2S5. The one reaction was NaAl2Cl7 Al binding P=O of phosphoramidate, a Lewis-acid attack. K2S5/thiazyl_phos MD is unstable twice at 2 ps (method or real S–N reactivity; C9 testing).
- C7: B3LYP-D3//GFN2 underbinds Me3N–BMe3 by 22 kJ/mol (Me3P–BMe3 −2). MP2/SCS-MP2 check running. All BH3 adducts permanent at 77–111 K.
- C4: neat HF strips all bound letters; buffered HF (H0 ≈ −6) switches Cu-imidazole/MeS−. Currency candidates: sulfonyl imidazolide −50, phosphoryl imidazolide −30 kJ/mol. Carbamic acid in liquid CO2 is ≈ −3 (reversible).
- C9 early (GFN2): S8 sulfurises P(III) (−56 to −66) and B–H (−16 to −26); neutral N–H→N–S is +50.
- C9 DFT (B3LYP-D3BJ/TZVP; GFN2 underbinds P=S by ~45/bond). In S8, these fail: P(III) (−103 to −114), B–H (−70 to −77), polysulfide/disulfide backbones (S–S homolysis 69–101 ≪ G_dec 202). Phosphazene is at risk (P=N → P=S, −34; needs a barrier). These pass: phosphoramidate P–N (+68), N–H (+94 to +102), B–S, and letters Me3N/Me2S/MeSCN (≥ +18). S-rich 4-mers are insoluble (χ 1.1–1.8). The phosphoramidate δ match (χ≈0) used different letters, so it is not like-for-like yet; C9 is rerunning it with S8 letters. **Sulfur lead: phosphoramidate backbone + S8 letter set at ~400 K.** Explicit-S8 MD and the ionic-amine route are running.
- C10: readout2 69/69 done. GFN2 geometries failed for SO2–Mg/Zn/Ca, H2S–Ca and Mg–HS−/MeS−, so those are VOID pending DFT re-opt (~20 species). Usable: H2S–Zn/Cu/Mg, SO2–Cu, HF–Ca.
- C7: CP-MP2/TZVP reproduces Me3N–BMe3 71 (exp 73.6) and Me3P–BMe3 70 (exp 69), ±8 kJ/mol (large BSSE). CP-MP2 correction is now applied to all pairs; B3LYP N–B values were ~20 too weak.
- C7 (CP-MP2-corrected dative links, nova/cold/RESULTS.md on ws7-cold). These fall inside the reversible window: N2 77 K: OMe2–BF3, SMe2/MeCN/OMe2–GaMe3, SMe2–AlMe3; 94 K: PMe3–BF3, py–BMe3 (quinuclidine/PEt3–BMe3 B3LYP-only). 111 K: few; 184 K: none (NMe3–BF3 91, just out). Steric tuning matches Brown (NEt3 25 weaker than NMe3; 2,6-lutidine no adduct). HSAB letter discrimination 16–23 kJ/mol. Best 2-letter sets with the fast-ligation floor: N2 {BMe3:SMe2, BF3:OMe2} margin 17; C2H6 184 K {BH3:SMe2, AlMe3:MeCN} margin 18. **Reversible dative links exist for cold liquids.** Exchange TS (GFN2 interchange hump ~28) and bulky pairs are running.
- C7 update: all 37 pairs are MP2-corrected. The CH4 111 K window now holds 5 links (55–62 kJ/mol: quinuclidine–BMe3, Et3P–GaMe3, Et3N–GaMe3, Me3P–BEt3, py–BEt3). Base exchange at Me3B–NMe3 goes by **interchange**, with a hump of ≈ +26 (B3LYP/SVP upper bound) against ~46 for dissociation. Implication: link lifetime is set by the free-base concentration, not by G_dec alone. A cell needs either low free Lewis base or bulky pairs that block associative attack. The free barrier is running.
