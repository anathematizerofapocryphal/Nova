# Nova cell design guidelines (from the life-requirements analysis, 13 Dec 2026)

Source: the uploaded cross-paper analysis (life-requirements-analysis.md). Each guideline
says what the papers require, how it applies to the nova system, and what we already
know from our own calculations. **The user's original rules win wherever they conflict
with the papers.** Conflicts are listed in section B.

Rules that override the papers:
- no assumed backbone, linearity, H-bond letters or amide chains;
- polarity and H-bonds aren't special;
- water only in trace amounts;
- inorganic and poorly studied solvents stay in unless definitely ruled out;
- different solvents can do different jobs;
- replication only has to beat planetary or climatic change.

## A. Guidelines

### A1. Free energy: name the disequilibrium and the currency
**Papers.** A sustained disequilibrium is non-negotiable; this follows from the second law. McKay argues that the form of energy matters, and that redox and light are worth far more than heat flow. Bains argues that protons may not work as a currency outside water.

**Nova.**
- Our calculations support Bains, at least in part. Liquid NH3 has protons (NH4+/NH2−), but NH4+(NH3)4 can't protonate a bound letter: it costs +67 to +96 kJ/mol. So a proton-gradient currency is weak in NH3.
- Candidates to test:
  - **Redox:** Cu(I)/Cu(II), which we already need for readout. Solvated electrons, which NH3 uniquely supports, are probably too reducing to use directly.
  - **Activated link monomers:** B–N dehydrocoupling (−15 kJ/mol, releases H2) is the only exergonic link-forming step we have.
  - **Polysulfide/S–S exchange:** this would be H2S-phase chemistry.
- **Rule:** every link-forming step must be coupled to a driving force larger than the dissipation floor in A8. Dehydrocoupling alone (−15) is marginal, so activated monomers are probably needed.

### A2. Liquid medium: check the kinetics and the density
**Papers.** Diffusion-limited rates scale as T/η. Bains also wants the fluid's density to be close to the density of the macromolecules.

**Nova.**
- **Kinetics favour NH3.** At 240 K, η is about 0.25 mPa·s, so T/η is roughly 3× water's. Diffusion is fine.
- **Density is a real flag.** NH3 is 0.68 g/mL. P/S/metal-rich polymers are about 1.3–1.8 g/mL, so they sink.
- **Size estimate.**
  - A 1 µm cell with Δρ ≈ 0.7 settles at about 1.5 µm/s, while its diffusion coefficient is about 1.4e-12 m²/s. The Péclet number is about 0.5, which is borderline.
  - Single macromolecules are unaffected.
- **Rule:** keep nova cells at or below ~1 µm, or include low-density components (hydrocarbon or B–H-rich phases). Alternatively, let them sit in a sediment or interface habitat, which is acceptable under the user's "different solvents, different jobs" rule.

### A3. Autocatalytic closure (RAF)
**Papers.** Every reaction must be catalysed from inside the network or from the food set, and every reactant must be buildable from the food. A RAF appears once there are about 1–2 catalysed reactions per molecule. Metal ions are plausible first catalysts. Blokhuis's core type V tolerates about 3× more side reactions than the other core types.

**Nova.**
- Metal ions already do our readout (Cu/Mg), so they belong in the food set.
- **Rule:** before claiming self-replication, write the full copy-plus-translate cycle as a reaction/catalysis graph and check two things:
  - (a) it is a RAF;
  - (b) its stoichiometric core has no conservation law that blocks growth.
- Prefer type-V-like cores.
- This turns the pending "full cycle model" into a concrete test.

### A4. Information carrier: property-constancy under mutation
This is the deepest general rule.

**Papers.** The carrier's bulk properties must barely change when the message changes. Benner's polyelectrolyte backbone is one way to achieve that in water. phNA and PNA-in-acid show it is not the only way, and that "charged" depends on the solvent.

**Nova.**
- The protein needs the opposite property: letters must strongly control the fold. So one molecule in one solvent can't do both jobs.
- Our options:
  - **(i) Same chemistry, two solvents.** This uses the user's "different jobs" rule. B–N in SO2 is sequence-insensitive (3/6 distinct folds, pairD 0.38), which suits a carrier phase. mixPA_BN_one in H2S is sequence-sensitive (6/6, pairD 0.58, gap 48 kJ/mol), which suits a protein phase.
  - **(ii) Two chemistries.**
  - **(iii) A carrier whose letters sit on a dominant charged backbone.** In NH3 (ε ≈ 22), a repeating anionic P–N⁻ backbone is possible, but ion pairing is strong.
- **Rule:** measure property-constancy directly. Across random sequences of the candidate carrier, compute the spread of solvation free energy and Rg. The carrier should have a small spread; the protein should have a large one.

### A5. Regular geometry for every letter (the "aperiodic crystal" rule, generalised)
**Papers.** Letters of uniform size make copying sequence-independent. Hachimoji adds H-bond complementarity.

**Nova.**
- The user's rule says H-bonds aren't special. In our design, complementarity comes from metal-coordination preference (hard/soft), not pairing.
- The general rule that survives: every letter–metal readout complex should have a similar size and geometry, so the reader and copier work on any sequence.
- **Rule:** check the spread in M–L distances and in footprint across letters in the readout geometries (the data already exists in inorganic/readout).

### A6. Fidelity: error threshold and decay threshold
**Papers.** The maximum genome length is about ln(s)/(1−q). Szathmáry's relaxed threshold allows about 7,000 units at q = 0.999. Replication must also outrun decay.

**Nova.**
- **Error threshold:**
  - Cu/Mg reader errors are 4e-10 to 4e-7 per letter, so length is not limited by error.
  - Cu/Ca is about 1e-3, giving a few thousand units, which is still enough.
- **Timescales:** the reader is slow (a 100-mer takes 3.1 years at 240 K and 7.6 days at 270 K). That is fine under the user's rule, but it needs this ordering:
  **τ_copy < τ_link < τ_climate.**
- B–N links need an ammonolysis barrier of at least ~95 kJ/mol to last years at 240 K.
- **Rule:** report all three timescales for every design.
- **Choices this leaves:** Cu/Ca is faster and sloppier; Cu/Mg is slower and accurate. Both are allowed.

### A7. Evolvability: dense neutral networks
**Papers.** Many sequences should map to each fold. Phenotype robustness goes with phenotype evolvability (Wagner). Common phenotypes are more evolvable.

**Nova.**
- foldscreen measures the diversity of folds but not their robustness.
- **Rule:** for each lead family, measure the fraction of single mutants that keep the fold (Jaccard > 0.5 against the wild-type map).
- **Started today:** a 24-mutant scan of absbspaa in mixPA_BN_one with H2S, queued as jobs `_mut0`–`_mut3`.
- **Target:** a robustness well above random. Many distinct folds (high pairD) and high robustness are compatible; Wagner says that combination is ideal.

### A8. Thermodynamic cost of durability (England)
**Papers.** The minimum heat per copy grows with ln(τ_decay/τ_copy). More durable products cost more at a given growth rate.

**Nova.**
- Our slow-replication allowance helps here, because a long τ_copy lowers the floor.
- **Rough per-link estimate, my inference:** the floor is about RT·ln(τ_link/τ_copy).
  - At 240 K, with τ_link at 100 years and τ_copy at 3 years, that is about 7 kJ/mol per link.
  - England's fuller polymer bound gives a higher figure, roughly 30 kJ/mol per link for a 100-mer.
- So each link needs a driving force somewhere between about 10 and 30 kJ/mol beyond its formation free energy. Dehydrocoupling at −15 is not enough on its own. This links back to A1.

### A9. Compartment: required by the user, but the form is open
**Papers.** Some authors require a compartment (Ruiz-Mirazo); others say it may be dispensable (Bartlett & Wong). Multicompartment autocatalysis resolves the paradox of specificity.

**Nova.** The user's spec says a cell exists and is copied at division, so we need one. Options without lipids:
- NH3/alkane two-phase droplets (they are partly immiscible);
- coacervates of oppositely charged inorganic polymers;
- mineral pores;
- liquid-sulfur or molten-salt droplets (needs the promised explicit-solvent simulations).

**Rule:** the boundary must be copyable. Either it grows from the network's own products (it sits inside the RAF), or it is a phase that splits mechanically.

### A10. Chirality
**Papers.** Encoded polymers need homochirality.

**Nova.** Phosphoramidate P(V) is stereogenic, and the phNA polymerase accepted only the Sp form.

**Rule:** list the stereocentres in each backbone unit. Either prefer achiral units (B–N and phosphazene are achiral at the backbone, and letters attached via CH2 add no stereocentre), or include a mechanism that breaks the symmetry.

### A11. Catalysis should compress the spread of rates
**Papers.** Catalysis compresses the range of rates from about 15 orders of magnitude to about 3–4.

**Nova.**
- Metal-exchange rates already span about 10 orders: Al at 1.3 s⁻¹, Cu(II) at 4e9 s⁻¹ at 298 K.
- Cold slows everything else further.
- **Rule:** in the cycle model (A3), check that every catalysed step falls within about 3–4 orders of the slowest required step.

### A12. Judge the organisation, not single molecules
**Papers.** Function is relational. Ruiz-Mirazo's four controls are kinetic, spatial, energetic and variability control.

**Nova.** Score each full design on all four, plus the three timescales in A6. Don't crown a backbone on fold score S alone.

## B. Where the paper set conflicts with the user's rules (rules win)

- **Linear polymer, H-bond pairing, repeating backbone charge (Benner, Hoshika):** treated as single implementations, not requirements. A4 and A5 keep only the general core: property-constancy and regular geometry.
- **Water, reduced carbon, lipid membranes, McKay's −15 to 122 °C window:** these are terran defaults and are ignored.
- **Protons as the currency:** not assumed. Our NH3 data argues against them anyway.
- **Speed (Benner's "millisecond life", England's growth-rate framing):** under the relative kinetic rule, slow is acceptable, and that actually lowers the thermodynamic floor (A8).

## C. Gaps the papers leave that we can fill computationally

1. **A non-water carrier with shown function.** No paper has one; our reader model plus a copy-cycle model is a start.
2. **A concrete non-proton energy currency** (A1). Next calculation: the ΔG of activated B–N, P–N and S–S monomers in NH3.
3. **Mutational robustness** (A7). Running now.
4. **Property-constancy** (A4). Calculation needed.
5. **The RAF test of the full cycle** (A3).

## D. What the MIT group's (Seager, Petkowski, Bains) work changes

Detailed notes are in lit/MIT_solvents.md. A Haiku subagent read the sources; the framework review's NH3/H2S/SO2 verdicts could not be read in full and are unverified.

- **The case against NH3 is not based on data.**
  - Their objection to liquid NH3 (2020 silicon review) rests on planetary abundance plus a qualitative ammonolysis argument.
  - They say themselves that Si chemistry in NH3 is unstudied.
  - Our link-chemistry results supply the missing ammonolysis thermodynamics for non-Si links. At 1 M, PN1 is +58.7, PA1 +12.1, BN2 +15.2 and SA1 +13.2 kJ/mol. All positive values mean the links are stable against NH3.
  - Kinetic barriers are still missing.
  - **Guideline:** treat the ammonolysis barriers (≥ ~95 kJ/mol needed for B–N) as the next decisive calculation. It answers the published objection directly.
- **Their cryosolvent solubility rejection** (liquid N2, below ~100 K) does not transfer to NH3 at 240 K.
- **SO2:** no rejection found, only missing data. It stays in.
- **H2S:** rejected on abundance only, not chemistry. Per the user's rules it stays in as a minor-phase or role solvent.
- **The acid switch:**
  - It fails in NH3 (protonating a bound letter costs +67 to +96 kJ/mol).
  - Their concentrated-sulfuric-acid stability data (many heterocycles stable for a year) suggests a strong-acid microphase or interface could host the protonation step instead.
  - This is a "different solvent, different job" option; it needs computing.
- **Format worth copying:** their NMR stability-assay format (multi-timepoint degradation tables) is a good template for reporting our link lifetimes.
