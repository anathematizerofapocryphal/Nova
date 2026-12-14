# Adversarial review of the screen's assumptions

Tags: [C] quick calculation done here; [M] from memory, not re-checked; [W] web-checked (URL given). Kinetic factors are logarithmic: a factor of 10 changes a barrier by only 5.7 kJ/mol at 298 K. So the **yes/no exclusions** (rows 1–7) matter far more than the timescale numbers (rows 13–16).

## 1. Ranked table

| # | Assumption | Verdict | Workaround or counter-argument | What it reopens | Cheapest test |
|---|---|---|---|---|---|
| 1 | Verdicts in inorganic_and_unusual.md (#6, #7, #11, sub-Neptunes) | **Unnecessarily restrictive (stale)** | They still use the old absolute bar (311 kJ/mol at 750 K, 589 at 1400 K). The relative rule only needs a gap of RT ln(N·n_s/r): 86 kJ/mol at 750 K and 161 at 1400 K (r=1); 43 and 80 with r=1e3 [C]. Example: C–C cracking at 800 K has τ ≈ 1.9e3 s [C, from the doc's own Ea and A]. That is fine if t_gen ≤ 2 s (r=1) or ≤ 30 min (r=1e3), and high-T steps are fast. | Carbonate melts, fluoride and chloride melts, high-T organics, crystal genes in silicate melts | Re-run every "firm" verdict with physics.kinetic_window() |
| 2 | #14/#18: constant T, one pure liquid | **Unnecessarily restrictive, and needed** | Cycling separates strands (the screen ignores product inhibition, see §3). It also switches between "dynamic" and "locked" chemistry, so copying and storage need not share one T. Gradients concentrate monomers (thermophoresis in pores: Baaske 2007 PNAS [M]). Freeze-out and evaporation concentrate solutes. Mixtures widen liquid ranges. | Every solvent: it removes the 1 M monomer assumption and the strand-separation problem | Two-temperature version of kinetic_window(): copy at T_hot, store at T_cold |
| 3 | #12: information in one polymer, translated into another | **Unnecessarily restrictive for the origin stage** | A single polymer can both template and fold (an RNA-world analogue). Functional polymers have self-replicated: Ghadiri's coiled-coil peptide, 1996 [M]. Inorganic autocatalytic sets exist: molybdenum-blue {Mo36} templating {Mo154}, Miras et al. PNAS 2020 [W: https://pmc.ncbi.nlm.nih.gov/articles/PMC7245103]. Translation can come later. | Solvents with a code but no second polymer chemistry: H2SO4, melts, Titan | Literature check: has a {Mo}-blue or polyoxometalate (POM) autocatalytic set been run in H2SO4, formamide or nitrate melts? (Shown so far in acidic water only.) |
| 4 | #6: halide melts (Debye length ~0.1 Å, anion swamping, no H) | **Wrong physics + workaround** | A Debye length smaller than one ion is meaningless. Concentrated ionic liquids show charge ordering, and the disputed "underscreening" gives decay lengths of nm (Lee et al. Faraday Discuss. 2017 [W: https://ar5iv.labs.arxiv.org/html/1701.08151]). Recognition in melts goes through **coordination chemistry**: MCl4^2-/MF6^n- geometry and ligand-field stabilization energy (LFSE) differences of tens of kJ/mol [M]. That gives a metal-identity code, with the anion as the ligand rather than the enemy. ZnCl2 and acidic AlCl3 melts are low in free anion. | Chloride, fluoride and nitrate melts, as metal-sequence or cluster codes | DFT/LFSE table of M^2+ (Mn–Zn) tetrahedral vs octahedral preference in Cl⁻ and F⁻ |
| 5 | #5: superacids (P1/P2) | **Has workarounds** | (a) Venus droplets are 75–98% H2SO4. The acidity function H0 changes by several units across that range [M], so letters with graded pKa become **charge-state letters**. (b) Divalent letters: charge-code error 3e-4 at z=2 in H2SO4 (vs 0.13 at z=1) [C]. (c) Hunter's own formula makes contacts between two groups that are both weaker than the solvent *attractive*: in H2SO4, α=β=1 gives about −10 kJ/mol [C], a solvophobic polar code. (d) Metal-mediated pairs (Ag⁺, Hg²⁺) with non-basic π- or S-donors. Nucleobases survive >1 yr in 98% H2SO4 [W: https://pmc.ncbi.nlm.nih.gov/articles/PMC11035925]. | Venus clouds, at higher fidelity than "few %" | Hunter contacts for weak groups at αS 5.3, βS 3.35; pKa ladder vs H0(wt%) |
| 6 | #4: charge codes need free ions | **Has workaround** | In apolar media the *letter* can be the ion pair or zwitterion: antiparallel dipole pairing (merocyanine dimers bind very strongly in methylcyclohexane, Würthner [M]). Orientation (+− vs −+) is a binary code. Multivalent letters scale U by z1·z2. Contact ε is far below bulk ε (dielectric saturation), which makes the primitive model pessimistic for formamide and HCN. | Toluene, CO2, alkanes and Titan for charge/dipole codes; formamide and HCN with z=2 | Gas-phase plus PCM dimer energies of two zwitterion orientations (xTB is enough) |
| 7 | #7: network melts scramble | **Partly sound, too broad** | True for sequences built from the solvent's own bridging bonds. False for crystals nucleated from the melt (polytype stacking), for clusters bonded more strongly than the network (POMs in phosphate melts [M]), and near the glass transition Tg, where relaxation time is ~100 s by definition. | Borate and phosphate melts near Tg; heredity in crystals | Viscosity-temperature data: time window between Tg and the liquidus |
| 8 | #8: cold liquids need barriers ≤ 37 kJ/mol | **Has workaround** | At 94 K, a 5 kJ/mol shape or dispersion difference gives an error of 1.7e-3 [C]. **Apolar letters** therefore work and also remove the polar-insolubility problem. Barrier-free steps (association, proton transfer, radical recombination), H-atom tunnelling, radiolysis. Co-crystals form there (benzene–ethane, Cable et al. [M]), so co-crystal stacking heredity is possible. The barrier bound covers only uncatalysed origin steps. | Titan seas | Dispersion-only Δ(binding) for isomeric C4–C6 letters on an alkane template (xTB) |
| 9 | #10: folding needs G > 1.3 | **Unnecessarily restrictive** | Metal crosslinks, covalent crosslinks, and H-bonded foldamers that fold in CHCl3 (Huc quinoline oligoamides; Gellman β-peptides [M]). Folding at an interface or on a surface. In melts *every* neutral solute is solvophobic. | Toluene, CO2, alkanes, Titan | Literature check: foldamer stability in apolar solvents |
| 10 | #16: equilibrium fidelity only | **Unnecessarily restrictive** | Stalling after mismatches is >100× slower, which raises effective fidelity (Rajamani et al. JACS 2010 [W: https://pmc.ncbi.nlm.nih.gov/articles/PMC2857888]). Thermal cycling can preferentially melt mismatched duplexes. Hopfield-type proofreading can be driven by an energy cycle. | Marginal codes: formamide, HCN, hydrazine, H2SO4 | Error threshold with a stalling factor s: μ_eff ≈ μ/s |
| 11 | #15: neutral solvolysis thermodynamics | **Incomplete both ways** | Exergonic ≠ fast. Peptides and DNA are thermodynamically unstable in water but last 1e2–1e7 yr [M]. Duplexes, folding and adsorption protect bonds. Aprotic solvents (CO2, SO2, S8, alkanes, melts) are not covered at all, and their damage modes are oxidation, sulfonation, metathesis and racemization. No C–C or vinyl backbone is in the list. A **stable backbone with reversibly attached letters** (Ghadiri tPNA, Science 2009 [W: https://www.scripps.edu/news-and-events/press-room/2009/061109b.html]) makes the backbone barrier gap irrelevant. | Si–N, B–N and P=N backbones in NH3; dynamic-side-chain designs everywhere | Barrier estimates (xTB-NEB) for the 3–4 linkages closest to zero ΔG |
| 12 | #9: abundance assumes a pure bulk solvent | **Unnecessarily restrictive** | H2S, HF and amines as co-solvents. Ammonia-salt liquids. Fluoride-rich volcanic fluids. | H2S, amines, HF as minor components | Add binary mixtures to SOLV with ideal-mixing ε and γ |
| 13 | #2: repair factor ≤ 1e3; damage ≤ 1 per genome | **Restrictive** | Human cells repair ~1e4 lesions per cell per day (Lindahl 1993 [M]), so the effective factor is much larger than 1e3. Non-lethal damage only adds to μ. Breaks are survivable with distributed or fragment genomes that are re-ligated on templates. | Gap is ~6–17 kJ/mol smaller | None needed; state r as a parameter |
| 14 | #3: 3 contacts, Hunter model | **Too optimistic in apolar media** (see §3), too pessimistic in polar media | Secondary electrostatic interactions (Jorgensen [M]) can add or remove 1e2–1e3 in K. Mismatches keep partial contacts. | Re-rank H-bond solvents | Pairwise DFT of the best match vs the best *wobble* mismatch |
| 15 | #13: P is scarce | Has workaround, low impact | Schreibersite and phosphite (Pasek [M]), volcanic polyphosphate [M]; phosphate's advantage is mainly a water advantage | P=N, P–N options | – |
| 16 | #1: N=1e3, n_s=1e3, 1e4 yr, 1e6 yr | Numbers mostly harmless (logarithmic); **habitat time too optimistic** (§3) | Parallel templated ligation of oligomers cuts n_s. | ±10 kJ/mol | – |
| 17 | #11: liquid metals and H2 excluded | **Mostly sound** | Only metal/salt interfaces as electrochemical templates | Interfaces only | – |
| 18 | #17: monomer sources | Restrictive | Fischer–Tropsch-type synthesis, meteoritic input, cyanamide, urea, ice radiolysis [M] | – | Literature table |

## 2. What the screen is missing entirely

- **Organic melts and deep eutectic solvents.** Molten urea, urea/ammonium-formate eutectics (Hud, Pasek and Gull phosphorylation work [M]), protic ionic liquids such as ethylammonium nitrate (micelles form; strong solvophobic drive [M]). They are water-free, H-bonded, have plausible abiotic origins, and give the "organic-cation melt" the doc says has no source.
- **Ammonia–salt liquids.** Divers' solution (NH4NO3·~1.2 NH3) is liquid at 25 °C with p < 1 bar [W: https://www.wikiwand.com/en/articles/NH3]; NH4SCN–NH3 behaves similarly [M]. This extends the NH3 world to warm temperatures at 1 bar and gives a tunable ionic strength.
- **Nitrile seas.** Acetonitrile (ε ≈ 36, 229–355 K) and HC3N, which Titan-type photochemistry produces. MeCN appears in mep.json but not in SOLV. It sits inside the charge-code window and is aprotic.
- **Liquid HCl/HBr** (volcanic) and CO2-expanded liquids (pressure-tunable polarity) [M].
- **Inorganic polymers and clusters:**
  - Polyphosphazenes with side-chain sequences
  - Polysilazanes and polyaminoboranes in NH3 (not attacked by water there)
  - (SN)x polythiazyl
  - Zintl polymers ∞[Ge9]²⁻ from alloys in NH3 or ethylenediamine [M]
  - Fe–S clusters
  - POM autocatalysis
  - Metal-mediated base pairs (Ag⁺–C, Hg²⁺–T; Shionoya, Ono [M])
  - Multivariate MOFs whose linker sequence is a pattern [M]
- **Heredity mechanisms:**
  - Stable backbone with dynamic letters (tPNA)
  - Fibre replicators that grow and fragment under shear (Otto, Science 2010 [M]); any dynamic covalent bond in any solvent
  - Amyloid or prion conformational templating
  - Viedma ripening (1-bit chirality heredity) [M]
  - Liquid-crystal ordering of short oligomers driving ligation (Bellini/Clark [M])
  - SiC polytypes on carbon-rich worlds
- **Settings:**
  - Ol Doinyo Lengai natrocarbonatite (an Earth analogue to sample)
  - Magma ocean/steam interfaces
  - Titan cryovolcanic contacts and impact melts
  - Titan polar-lake migration cycles
  - Ice–liquid veins (eutectic concentration) on NH3 worlds
  - The liquid–vapour interface under photolysis

## 3. Where the screen is too optimistic

1. **Monomer concentration.** Copy steps are bimolecular at a 1 M standard state, but abiotic monomers are probably at µM or below. Damage acts at solvent concentrations of 30–55 M. Going from 55 M to 1 µM costs +44 kJ/mol at 298 K and +35 kJ/mol in NH3 at 240 K [C]. That is **larger than the whole barrier gap** (34 and 28 kJ/mol). A concentration mechanism is required, not optional.
2. **Product inhibition and template self-folding.** Contact energies of −13 to −23 kJ/mol (SO2, CO2, H2S) imply duplexes that never melt and templates that fold on themselves. The errors of 1e-12 to 1e-18 in hbond.json are artefacts. Use single-contact letters plus a cycle. Benner's polyelectrolyte argument (sequence-independent behaviour needs a repeating charge [M]) is unaddressed in apolar solvents.
3. **Mismatches keep partial contacts** (wobble, tautomers, shifted register). Real ddG is less than 3c, so apolar-solvent errors are likely 1e2–1e4× too small.
4. **NH3 charge code is internally inconsistent.** lB/r = 6.2 fails the screen's own "counter-ions bound if > 4" rule, yet an error of 4e-6 is reported. On a 6 Å-spaced polyion, Manning theory leaves only ~19% net charge (SO2: ~13%) [C].
5. **Habitat lifetime, not climate epoch.** Venus droplets settle out in ~months [W: https://arxiv.org/html/2404.05356v2]. Titan lakes migrate between poles on ~1e4–1e5 yr cycles [M]. Evaporative pools last years. A 1e4-yr doubling also lets template and copy diffuse ~44 m apart [C], so compartments or surfaces are mandatory.
6. **Missing constraints.** Activated-monomer lifetime must exceed the copy step (a second relative rule, omitted). There is no energy source for condensation. Racemization of stereocentres would ruin folding.
7. **NH3 β = 6.5 is inferred.** The NH3 H-bond ranking rests on it, and the sensitivity loop in hbond.py shows it matters.
