# Adversarial review 2: assumptions, missed solvents, missed storage methods

Tags: [W: url] checked on the web this session; [M] from memory, not re-checked; [C] computed here (script `/tmp/claude-0/s/494505667444/scratchpad/review2/checks.py`, output in `checks.out` next to it); [E] my estimate or reasoning, with no source. "First principles" means nobody appears to have studied the idea and the argument is mine.

## 0. Bottom line

1. **The NH3/oil lead survives, but only with conditions it does not state yet.**
   - It needs a water-poor world. Liquid NH3 sitting on water ice at 200–240 K dissolves 3–8 mol of ice per mol of NH3 until the liquid is water-majority [C, §6.8].
   - The oil droplet gives no thermodynamic shelter from ammonolysis. At equilibrium NH3 has the same activity in both phases, and the oil holds about 0.3–1.5 M NH3 [C, §6.7].
   - Its best mechanism is not in the design yet. NH3 boils at 240 K at 1 bar, and the links are within ±15 kJ/mol of even. So day–night evaporation of NH3 can switch polymers between condensing and breaking. This is the NH3 version of wet–dry cycling, and it also removes the concentration penalty (§1.3).
2. **The Titan "template-release paradox" is wrong as stated.** Strands come apart one letter at a time, so the limit is the binding per letter, not the total. A 1000-letter strand with 15 kJ/mol per letter unzips in about 100 s at 94 K near its melting point, and a 1 K temperature swing changes the whole duplex by about 160 kJ/mol [C, §6.10].
3. **The screen only knows H-bond, charge and dative letters.** Two classes it never considers satisfy the user's relative kinetic rule better than anything screened:
   - **Redox-gated lability.** The labile/inert contrast Cr(II)/Cr(III) is about 5e13, which is 31 RT. The rule needs 13.8 RT [C, from W data].
   - **Stereosequence letters (R/S).** Abiotic synthesis supplies them automatically as racemates, and their fidelity improves in the cold: about 6e-3 per letter at 94 K for ΔΔG = 4 kJ/mol [C].
4. **Several "abundance" rejections assume a uniform planet.** Azeotropes, eutectics and evaporation turn minor components into majority liquids. Examples: the formic acid–water azeotrope has x = 0.57 formic acid [C]; 98% H2SO4 is itself an azeotrope; HCN–water eutectic veins [M].

---

## 1. Novel storage × solvent proposals

### 1.1 Screen of storage methods (all non-water)

"Copyable" means some physical route exists by which the pattern templates its own reproduction. "Directs synthesis" means the pattern can control what gets made.

| Storage method | Copyable? | Directs synthesis? | Lifetime vs relative rule | Verdict |
|---|---|---|---|---|
| **Metal-ion sequence on a bridged chain, locked by redox** (Cr, Co, Fe, Ru on –CN–/–NCS– bridges) | Plausible. A labile M(II) is selected at each site, then oxidised to inert M(III) (§1.2 A) [first principles] | Yes. The chain is itself a multi-metal catalyst and electron wire | Contrast 1e12–5e13 between labile and inert states, i.e. 28–31 RT, against 13.8 RT needed [C] | **Top novel candidate** |
| **Stereosequence (tacticity)**: R/S pattern on one monomer type | Yes in principle. Stereocomplex templating has precedent: radical polymerisation of methacrylates on stereoregular PMMA templates, Serizawa et al. Nature 2004 [W: https://www.nature.com/articles/nature02525.pdf] | Yes. Tacticity sets helix and turn geometry, so the stereo-sequence is a fold code | Quaternary stereocentres never racemise | **Strong**, best in cold apolar liquids |
| **Stacking sequence (polytype) in layered crystals grown from a flux** | Yes. Frank spiral growth at a screw dislocation repeats the step's stacking every turn, and fragments pass it on [M] | Weakly, through the exposed edge and defect pattern (catalysis, templating) | Very long | Scaffold or organiser, not a nova protein |
| **Composition stacking (which metal is in which layer)** | **No** [first principles]. Lateral growth takes whatever composition the melt supplies, not the layer below | – | – | Reject as a genome |
| **Positional isomers in mixed-metal clusters** (polyoxometalates, thiometalates) | Weak. Few isomers are made selectively, and templating is shown only for Mo-blue in water | Strong. POMs are versatile catalysts | Isomers interconvert at modest T [M] | Better as the **product** (an inorganic "nova protein") than as the genome |
| **Oxidation-state (electron-position) pattern**, mixed valence | No. Electrons hop with barriers of about λ/4 ≈ 10–30 kJ/mol, i.e. ns to ms [M/E], failing the relative rule | Can drive redox catalysis | Fails unless locked by a chemical change, which turns it into the redox-gated proposal above | Reject alone; works as part of A |
| **Spin-state pattern** (Fe(II) triazole spin-crossover chains) | No. Cooperativity moves domain walls and erases independent bits [M] | – | – | Reject |
| **Isotope pattern** (H/D, 12C/13C) | No. Binding isotope effects of 1–10% give an error of about 0.48–0.50 per letter [C] | – | – | Reject firmly |
| **Ring-size or knot codes** | Only by templated synthesis. Ring-size equilibria are set by thermodynamics | Weakly | – | Low |
| **Ordered sublattices in ionic-liquid or liquid-crystal mesophases** | No template copying. They relax like liquids, in ns to s [E] | They organise reactions | Fails | Use as a compartment or medium, not as storage |
| **Sequence-defined inorganic polymers**: polysilane | No templating route | – | Si–Si: −78 kJ/mol in NH3 (project), fine in alkanes or SiCl4 | Needs a silicide-rich world |
| Polysiloxane | – | – | Very stable (+57 in NH3) | A **stable backbone carrying dynamic silazane letters** (+1 in NH3) is an inorganic tPNA [first principles]. Abiotic Si–C/Si–N supply is the obstacle |
| Polyphosphazene | – | – | P=N: −14 in NH3; fine in SO2 or CS2 | Side groups go on stepwise by P–Cl substitution, but there is no templating precedent |
| Polythiazyl, mixed S/Se chains | – | – | S–S/S–Se exchange is radical above 432 K. Below that, there is no recognition handle (ΔΔG < 2 kJ/mol) [E] | Low |
| B–N chains, boranes, carboranes | – | – | Carborane positional isomers are almost permanent (isomerise above ~700 K) [M] | Reject on boron abundance (B/H ~1e-9 [M]) unless evaporites concentrate it |
| **Composition-encoded autocatalytic networks** in salt melts | Yes, statistically (GARD-like) | Yes | – | Low evolvability [M]. Use only as a bootstrap |
| **Graphite intercalation staging** (FeCl3/AlCl3 in graphite, on carbon worlds) | No. Staging is an equilibrium pattern and does not grow into new graphite | Intercalants catalyse | – | Low |

### 1.2 Mechanism sketches for the most promising combinations

#### A. Redox-locked metal-sequence chains in a thiocyanate or cyanide liquid ("ligand-field genome") [first principles]

**Setting.** A reducing volcanic world where HCN meets polysulfide or H2S. Thiocyanate forms from CN⁻ plus sulfur [M]. Basalt or ultramafic rock supplies Fe, Cr, Mn, Co and Ni.

**Solvents.**
- Molten alkali thiocyanate. KSCN melts at 445 K [W: https://www.Wikipedia.com/wiki/Potassium_thiocyanate]; Na/K mixtures melt lower [E].
- Ammonia–thiocyanate liquids at 240–300 K. NH4SCN is highly soluble in NH3 [W: https://wikipedia.com/wiki/Ammonium_thiocyanate].
- Liquid HCN near 260–300 K.

**Letters.** The identity of an inert metal node in a chain of ambidentate bridges (–C≡N–, –N=C=S–): Cr(III), Co(III), low-spin Fe(II), Ru(II/III). With 3–4 metals this gives 1.6–2 bits per node.

**Writing and reading a letter.**
1. A labile M(II) ion (Cr²⁺, Co²⁺, Fe²⁺, Mn²⁺) sits at an open site next to a template node. Its residence time is 1e-8–1e-6 s at 298 K [C].
2. The template node selects which ion is "locked". It does this by the redox potential it presents across the bridge, and by the hard/soft end it exposes (N for hard ions, S or C for soft ones). Electron transfer across the bridge turns the matching ion into inert M(III). Cr–NC–Fe linkage and redox chemistry in Prussian-blue analogues is the known precedent [M].
3. A mismatched ion is not oxidised, stays labile and falls off. This is **kinetic proofreading by lability**, with no extra energy cycle.
4. Selectivity:
   - A redox mismatch of 0.2 V gives about 130× (Marcus, half the driving force entering the barrier) to 1.6e4× (full) at 240 K. A 0.3 V mismatch gives 1.4e3–2e6× [C].
   - The binding preference from ligand-field stabilisation energy (LFSE) multiplies on top of that.

**Relative kinetic rule.** Inert/labile exchange contrast:
- Cr(II)→Cr(III): 5e13 (31.5 RT)
- Co(II) vs Cr(III): 1.3e12 (27.9 RT)

The rule needs ln(1e6) = 13.8 RT [C, rates W: https://www.ionicviper.org/system/files/CFAE%20LO_2024.pdf]. The gap comes from d-electron configuration, so it holds at any temperature. No covalent backbone screened so far has a margin like this.

**Strand separation.** If template–copy contacts were also locked, the two strands would weld together. The design fix:
- Along each strand, nodes are joined by locked bridges.
- Between strands, contacts go through a labile spacer: Zn²⁺, Mn²⁺, or a K⁺/NH4⁺ ion pair.
- Release comes from a temperature step or from re-reducing the spacer.

This is a 2-D "ladder" geometry. It is the hardest part and is untested.

**Function.** A metal sequence is a sequence of redox potentials and Lewis-acid sites. That gives:
- directional electron transport (an electron-transport-chain analogue, i.e. energy coupling)
- multi-metal catalytic pockets
- catalysis of its own locking step

"Translation" could be the chain templating inorganic clusters (a POM-like or Fe–S-like product), or organic ligands. Both are speculative.

**Obstacles.**
1. Cr, Co and Ni are about 1e-3 to 1e-2 of Fe [M]. Fe(II)/Fe(III) alone has a contrast of only 2.8e4 (10 RT), which is too small [C]. Cr is the key element.
2. Cyanide and thiocyanate tend to build 3-D Prussian-blue lattices, not chains. That is a crystal code, not a strand.
3. Neat NH3 binds every metal site as an ammine, so the bulk solvent competes like F⁻ does in FLiBe. A thiocyanate melt avoids this because the solvent anion is also the bridge.

**Decisive test.** In KSCN–NaSCN melt, or NH3/NH4SCN at 240 K, give a [Fe(CN)6]⁴⁻ or [Co(CN)6]³⁻ node a choice between Cr²⁺, Mn²⁺ and Co²⁺. Measure which one is locked, and the fraction of mismatched ions still exchangeable after the lock time. Before that, a cheap paper test: angular-overlap LFSE plus redox potentials for M(II)/M(III) on N-cyanide versus S-thiocyanate sites. This needs no DFT.

#### B. Stereosequence code in cool alkane seas ("tacticity genome") [first principles, with a polymer-chemistry precedent]

**Setting.** Ethane–propane or propane–butane seas at 120–230 K. Possible worlds:
- a Titan-composition moon or planet with 2–5× Titan's insolation
- a carbon-rich world
- an H2-greenhouse world

Propane needs only 0.22 bar at 200 K and 2.1 bar at 250 K; ethane 2.1 bar at 200 K [C].

**Letters.** R or S at a stereocentre of one monomer, for example a nitrile or alkene with a quaternary or non-acidic stereocentre so it cannot epimerise. Two monomer types give 2 bits per unit.

**Supply.** Abiotic synthesis makes racemates, so both letters arrive at equal concentration automatically. No other code gets its alphabet supplied this cheaply.

**Writing a letter.** Templated chain growth. Barrier-free or low-barrier radical or photochemical addition is compatible with a copy-step ceiling of 48–80 kJ/mol at 120–200 K [C]. The template's helix or stereocomplex selects which face of the incoming monomer adds.

**Precedent.** Polymerising methacrylates in the presence of isotactic or syndiotactic PMMA gives stereoregular products by stereocomplex formation (Serizawa, Hamada, Akashi, Nature 2004 [W: https://www.nature.com/articles/nature02525.pdf]). Stereocomplexes form in organic solvents [M].

**Fidelity.** Per-letter error exp(−ΔΔG/RT) [C]:

| ΔΔG | 94 K | 150 K | 200 K |
|---|---|---|---|
| 4 kJ/mol | 6e-3 | 4e-2 | 9e-2 |
| 8 kJ/mol | 4e-5 | 1.6e-3 | 8e-3 |

So shape and stereo codes get **better** as the liquid gets colder, which is the opposite of the project's conclusion for Titan. Stereo letters also need no polar groups, so the 1e-8 polar-solubility problem disappears.

**Template release.** Use near-Tm thermal cycling (§6.10). Per-letter ΔH of 15–25 kJ/mol unzips quickly at 94–150 K.

**Function.** In vinyl-type chains, tacticity sets the conformation: isotactic runs form helices and syndiotactic runs form zigzags. A stereo-sequence therefore codes the order of turns and helices. Functional side groups (nitrile, amine, pyridyl from the feedstock) are then placed in 3-D by the stereo pattern. The result is a "nova protein" built from one or two monomer types whose fold is coded by chirality.

**Obstacles.**
1. Stereocontrol in radical additions is usually weak: 60–80% from chain-end control [M]. Template control has to beat chain-end control.
2. Only 1 bit per letter, so long strands are needed.
3. Catalytic versatility with few side-group types is unproven.

**Decisive test.** Radical or photo-polymerisation of a methacrylate or acrylonitrile analogue in heptane or propane at ≤ 200 K, with and without a stereoregular template. Measure tacticity transfer by 13C NMR triads. Cheap computational pre-test: force-field ΔΔG for meso versus racemo addition next to a model stereocomplex in an alkane continuum.

#### C. NH3-activity-cycled dynamic polymers at an NH3/oil boundary ("ammonia wet–dry") — the lead, repaired

**Solvent and setting.** A water-poor, reducing, carbon-rich world (C/O ≳ 1 keeps O tied up in CO and silicates) with NH3 pools and hydrocarbon slicks at about 220–260 K and about 1 bar. On a tidally locked M-dwarf planet, the terminator or the day–night cycle crosses the NH3 boiling point.

**Letters.** Linkages near ±0 kJ/mol in NH3 (project data):
- amidine +4
- silazane +1
- B–N −7
- amide +4

with abiotic H-bond letters on the side (imidazole/amidine: contact −7.4 kJ/mol in NH3, project).

**Cycle.**
- **Evaporation.** NH3 activity drops to 1e-2–1e-3, which pushes every near-neutral condensation by 9–14 kJ/mol toward links at 240 K [C]. Monomers concentrate by the volume ratio, which pays the 35 kJ/mol concentration penalty.
- **Re-flooding.** Partial ammonolysis follows. Duplexed or folded strands survive preferentially, which selects for template-protected sequences.
- The night phase gives near-Tm strand separation.

**Interface role.**
- Oil keeps hydrophobic polymers together while NH3 is absent.
- The interface gives an amphipathic folding drive of about 0.9–3.6 kJ/mol per residue for γ = 5–20 mN/m [C; γ is an estimate].

**Decisive test.** Take an amidine- or aminal-linked oligomer. Dry it under NH3 to activity 1e-2 at 240 K, re-flood, and measure the change in length distribution over cycles, with and without a complementary template. In parallel, run the phase-equilibrium check in §2 (A1).

#### D. Polytype heredity in layered sulfides grown from polysulfide fluxes, coupled to an organic phase [Cairns-Smith idea moved to a non-aqueous flux]

**Setting.** Io-type sulfur volcanism with Na and K (both seen in Io's torus [M]). Alkali polysulfide melts at about 450–550 K [M]. Polysulfide fluxes are a standard way to grow metal chalcogenides [M].

**Letters.** A/B/C stacking positions of MoS2-, FeS- or SnS2-type layers.

**Copying.** Spiral growth around a screw dislocation copies an n-layer step every turn. Shear fragments carrying the dislocation become daughter crystals. The composition of a layer is **not** copied (see table), so only the stacking sequence is heritable.

**Function.** Polytype changes the edge sites and band gap, and so the photo- or electrocatalysis (for example H2 evolution or polysulfide reduction). Selection comes from which crystals make their own feedstock faster.

**Weakness.** Nothing like a folding, versatile polymer comes out of this. On an Io-type world there is no C/H/N. Worth doing only as the **organiser** for proposal A or C, on a world with both sulfur volcanism and carbon.

**Decisive test.** Literature check: do polytypes of MoS2 or SnS2 grown from polysulfide flux persist through repeated regrowth from seeds?

#### E. Inorganic "nova proteins" templated by a genome (reverse proposal) [first principles]

Clusters (POMs, thiometalates, Fe–S) are versatile catalysts but poor genomes. Use them as the **product**: an organic or coordination genome (A or C) binds cations in a pattern, and that pattern selects which cluster nucleates. For example, NH4⁺/K⁺ pairs in NH3 templating Mo/W–S cluster isomers, or POMs in MeCN or nitrate melts. This splits the job the way the user asked: information in one part, function in another part copied at division.

**Test.** Does a cation-patterned template change the isomer ratio of [Mo3S13]²⁻-type or Keggin products in a non-water medium?

---

## 2. Assumptions table (ordered by effect on the ranking)

| # | Assumption (where) | Verdict | Why | Consequence | Check that settles it |
|---|---|---|---|---|---|
| A1 | An NH3 sea is "common beyond snow line" (physics.py:21) and can be NH3-majority | **Wrong as a default** | Solar N/O ≈ 0.14 [M], so icy worlds have more H2O than NH3. Liquid NH3 on ice at 200–240 K dissolves 3–8 mol ice per mol NH3 until x_NH3 ≈ 0.1–0.25 [C, interpolated from the 176 K eutectic, W: https://dr.ntu.edu.sg/server/api/core/bitstreams/cb69bc9e-5a22-4e63-91c7-3825277ec695/content]. This breaks the user's "water minor" rule | The NH3 lead needs a water-poor world: C/O ≳ 1, water locked in hydrated silicates, or NH3 delivered after the ice is buried | Phase-equilibrium and mass-balance model: NH3 inventory vs exposed ice for C/O = 0.5, 1 and 1.5 disks |
| A2 | The apolar phase shelters information from ammonolysis (lead concept) | **Wrong thermodynamically, weak kinetically** | At equilibrium NH3 activity is the same in both phases, so link equilibria barely move. The oil holds x_NH3 ≈ 0.05–0.17, i.e. 0.4–1.5 M (regular solution [C]; 0.038 at 293 K and only 1 atm NH3 in cyclohexane [W: https://srdata.nist.gov/solubility/IUPAC/SDS-21/SDS-21-pages_1.pdf]). That is only 30–100× less NH3 than neat (7–9 kJ/mol at 240 K). Dissolved NH3 also weakens H-bond donors in the oil by 3–10 kJ/mol per contact (imidazole is worst) [C] | Oil-phase errors in hbond.json are far too optimistic. The oil's real value is concentration, folding at the interface, and keeping polymer when NH3 evaporates | Measure the NH3 partition into C6–C12 alkanes at 220–260 K; run hbond.py with a mixed-solvent term |
| A3 | Template release: total binding ≤ copy ceiling, so only ~10-letter strands (Titan) | **Wrong** | Strands come apart by stepwise unzipping. Each step costs only the per-letter enthalpy, and near Tm the total ΔG is about 0. Unzipping 1000 letters at 94 K with 15 kJ/mol per letter takes about 100 s; a 1 K swing moves the total ΔG by about 160 kJ/mol [C] | Reopens Titan, and every solvent, for long strands. The real limits are per-letter ΔH below the step ceiling (≤ 22 kJ/mol for 1 s steps at 94 K) and a small temperature swing around Tm | Zipper-model simulation with sequence heterogeneity: how wide is the melting range? |
| A4 | One fixed T per solvent (NH3 at 240 K, Titan at 94 K) (physics.py SOLV) | **Unnecessarily restrictive** | The required gap is always 13.8 RT, so the coldest T that still meets the copy ceiling is best. A copy barrier of 60 kJ/mol → 150 K; 80 → 198 K [C]. The liquid ranges under pressure are not used: NH3 to 405 K, ethane to 305 K, propane to 370 K [C]. Mixtures (propane/butane, NH3–salts) fill the 100–300 K gap continuously | Titan and hexane are two ends of one continuum. "Warm Titan" at 120–200 K is missed (§3) | Add T as a variable to kinetic_window(), with pressure from Clausius–Clapeyron |
| A5 | Damage = solvolysis only (solvolysis/reactions.py:29, GENERIC) | **Incomplete** | Exchange reactions (transamidation, transimination, silazane/aminal exchange, S–S metathesis, metal-ligand scrambling) reshuffle a sequence at ΔG = 0 exactly. Their barriers, not the solvolysis ΔG, set information lifetime. Amine-terminated chains in NH3 are internal catalysts for this | Imine, aminal and silazane links may be fine against NH3 but scramble against each other | Literature barriers for transamination/transimination in non-water media; add exchange reactions to the barrier list |
| A6 | Being "within ±15 kJ/mol of even" is informative | **Overstated** | Errors in implicit-solvent (PCM) ΔG for neutral reactions are ±10–20 kJ/mol [M], so the sign is not resolved. At µM monomer, any ΔG ≥ −15 means polymers exist only kinetically or under drive | Linkage ranking inside the ±15 band is noise | Benchmark one experimental equilibrium in NH3 (ester → amide goes to completion: consistent with −13) |
| A7 | Fuel and feedstock come from the NH3 phase; thioester is "fuel" (−44) | **Unchecked, probably a problem** | The solvent is the nucleophile. To beat 40 M NH3, the template must provide an effective molarity of 0.4–40 M, depending on how much faster the partner amine is [C]. Free µM partners capture ≤ 2.5e-6 of the activated monomer [C]. Thioester ammonolysis at 240 K in neat NH3 is not measured; my guess is minutes to months [E] | The second relative rule (activated-monomer lifetime) from review 1 is still missing and may be the binding constraint in NH3 | Find or measure the thioester and activated-amide ammonolysis rate in NH3 at 240 K; compare with templated aminolysis |
| A8 | Recognition = H-bond, charge or dative only (codes/) | **Unnecessarily restrictive** | Stereo/shape letters (err 6e-3 at 94 K, ΔΔG 4 kJ/mol [C]) and metal-identity letters with redox locking (31 RT [C]) are absent. Both suit exactly the solvents the screen rates worst (cold apolar, melts) | Re-rank Titan-type and melts upward | Add a stereo-code and a lability-code module |
| A9 | The relative rule is met by bond type at fixed T | **Has a workaround** | Redox state can switch a site between labile and inert during the copy cycle, so the gap does not need to come from bond chemistry | Opens inorganic melts and thiocyanate/cyanide liquids | §1.2 A test |
| A10 | Abundance verdicts treat each liquid as a planet-wide bulk phase (physics.py notes: "rare as bulk liquid") | **Restrictive** | Maximum-boiling azeotropes and eutectics make minority liquids majority locally: formic acid azeotrope x = 0.57 [C, 77.5 wt% M]; H2SO4 98%; HCN–water eutectic about −23 °C at about 75% HCN [M, not verified: search found only Coates & Hartshorne, J. Chem. Soc. 1931, 657, W: https://pubs.rsc.org/en/Content/ArticleLanding/1931/JR/JR9310000657]. A cell needs a pond, not an ocean | HCN, formic acid, nitriles and H2S come back as local solvents | Tabulate azeotropes and eutectics for each candidate with water, NH3 and hydrocarbons |
| A11 | Mixtures proposed without a redox and acid–base compatibility check | **Wrong in places** | Divers' solution (NH4NO3 + NH3) needs oxidised and reduced N together, which is implausible on one world. SO2 + H2S → S + H2O (Claus reaction). CO2 + NH3 → carbamate, and → urea + H2O when hot. H2SO4 sulfonates aromatics | Prefer NH4SCN, NH4Cl or NH4CN ammoniates. Treat CO2 + NH3 as a urea source, not just a conflict | Add a compatibility filter (redox couple, acid–base) to the screen |
| A12 | Charge-code errors from bulk ε (physics.py:100) | **Partly fixed, not used** | manning_net_fraction and concentration_penalty were added (lines 76–90) but the ranking still prints err_chg alone. Liquid NH3 lB/r = 6.2 means ion pairing (Griffin's conductance data agree) | NH3 charge-code error of 4e-6 is still listed and is not credible | Put the Manning and concentration columns into the ranked output |
| A13 | NH3 β = 6.5 inferred (hbond.py:41) | **Unresolved since review 1** | The sensitivity loop shows the NH3 H-bond code depends strongly on it | The NH3 code ranking is uncertain by orders of magnitude | One measured ¹H-NMR or IR association constant (e.g. phenol·N-oxide in NH3/alkane mixtures) |
| A14 | Only 1-bar surface oceans | **Restrictive** | Pressure sets which liquids exist and allows cycling near critical points: NH3 has Tc 405 K and Pc 113 bar, where ε falls from 16 to about 5 [M/E] and solubility swings sharply. H2-greenhouse worlds keep 250–350 K at 10–100 bar for Gyr [M] | Hot NH3, propane/butane and CO2-liquid worlds | Pressure axis in the screen |
| A15 | An exposed NH3 sea is stable | **Sound for the origin, not for a biosphere** | Photolysis destroys 1 km of NH3 in 8e6–8e7 yr without recycling [C], which is far longer than a 1e4-yr doubling but needs resupply or a haze for longer | No change to the origin ranking | Photochemical model with a haze |
| A16 | "Inside-out" folding is the only option in apolar media (interfaces_sources.md) | **Restrictive** | An interface with γ = 5–20 mN/m gives 0.9–3.6 kJ/mol per residue, which is 1–5 RT at 94–240 K [C]. Amphipathic folding at the droplet surface. Stereo-coded folding (B) | Apolar candidates gain a folding drive | Measure γ for NH3/alkane |
| A17 | Water as "small amount" never revisited (urea, ammonium formate and formamide routes all release water) | **Bites the rule** | Each condensation releases water. In a closed melt the water fraction grows, so water must escape (it is more volatile than urea) | Urea and formamide pools work only open to the air and warm | Mass balance per condensation cycle |

### Status of review 1's points

| Status | Points |
|---|---|
| Addressed | Relative kinetic rule (#1); inorganic file marked superseded; Manning and concentration functions added |
| Not addressed | Two-temperature window (#2); mixtures in SOLV (#12); stalling fidelity (#10); NH3 β (§3.7); activated-monomer rule (§3.6); none of the §2 "missing entirely" solvents screened |
| Partly addressed | Template release (§3.2): the Titan paradox uses the wrong limit (A3) |

---

## 3. Missed solvents and mixtures

ε, T and P are approximate. "Job" codes:
- **I**: information carrier
- **F**: folding medium
- **S**: feedstock or fuel phase
- **X**: interface partner

| Liquid | T / P | Where | ε and key properties | Job | Main obstacle |
|---|---|---|---|---|---|
| **Propane–butane–C5+ seas ("warm Titan")** | 150–280 K; propane 0.2 bar at 200 K, 2.1 at 250 K [C] | Titan-type bodies with 2–5× Titan insolation; carbon-rich worlds; H2-greenhouse worlds | ε ≈ 1.8; copy ceiling 60–110 kJ/mol [C]; polar solubility about 2000× higher at 190 K than 94 K (regular-solution term) [C] | I (stereo/shape/dipole), F at an interface | Still low polar solubility; monomer supply |
| **Ammonia–thiocyanate / ammonia–halide liquids** (not nitrate) | 230–320 K at ≤ a few bar [E] | Reducing, HCN- and S-bearing, water-poor worlds | ε ≈ 20–30 [E]; ionic strength can be tuned | I (proposal A), S | No phase data for NH4SCN–NH3 at planetary T |
| **Hot or supercritical NH3** | 300–405 K at 11–113 bar; supercritical above [C] | Deep layers of H2-greenhouse or NH3-rich worlds | ε 16.5 at 300 K, about 5–10 near critical [M/E]; solubility switches with P/T | Purification and release by P/T cycling | Required gap 35–46 kJ/mol; water ingress |
| **Methylamine, or NH3–methylamine** | 180–267 K at 1 bar | Photochemistry of CH4 + NH3 | ε ≈ 10 [M]; methylamine x ≈ 0.47 in hexane at 293 K [W, IUPAC SDS] | Co-solvent that brings NH3 and oil to a **consolute point**: mixing and demixing on day–night cycles, γ → 0, spontaneous emulsification | Hunter c = +0.3, i.e. no H-bond code [C]; abundance |
| **Acetonitrile and other nitrile liquids** (MeCN, propionitrile; HC3N mp about 278 K [M]) | MeCN 229–355 K | N-rich, warm, carbon-rich worlds; nitrile ponds from Titan-type photochemistry | ε 36; Hunter c −12.2, quaternary error 5e-5 (298 K) to 5e-6 (240 K) [C]; charge error 2e-3, lB/r 3.1 [C]; immiscible with alkanes [M] | I, with an alkane as X partner | Bulk abundance; HC3N polymerises |
| **Formic acid azeotrope pools** | 281–380 K, 1 bar; azeotrope x = 0.57 [C] | Evaporating pools on CO/HCN-rich worlds | ε 58; strong acid relative to NH3 | S (formylation, CO source), F | H-bond code weak (acid proxy c −1.1 [C]); decarbonylation |
| **Urea, urea–NH4 salt and ammonium formate melts** | Urea 406 K; urea–NH4NO3 eutectic about 318 K [M]; NH4HCO2 about 389 K [M] | Warm NH3 + CO2 (+HCN) evaporites | High ε [E]; strong solvophobic drive [E] | F, S (dehydrating condensation; biuret, cyanuric acid) | Poor H-bond code (c −2.0 [C]); water by-product (A17) |
| **Alkali thiocyanate melts** | KSCN 445 K [W]; mixtures lower [E] | HCN + polysulfide on volcanic reducing worlds | Ionic; the solvent anion is an ambidentate bridging ligand | I (proposal A) | Never studied as a prebiotic medium; thermal limit about 500 K? [E] |
| **NH4SCN melt** | About 422 K; isomerises to thiourea [M] | Same | Protic ionic | S (thiourea, H2S) | Decomposition |
| **Alkali polysulfide melts** | About 450–550 K [M] | Io-type worlds with Na and K | Strongly nucleophilic and reducing | Growth medium for crystal or cluster codes (D) | No C/H/N on Io-type bodies |
| **Liquid S8 / liquid SO2 pair** | 390–430 K needs SO2 above about 40 bar [C, from Pvap] | Io-type subsurface (SO2 aquifers) | Immiscible pair [E] | X | Elements; no recognition chemistry |
| **Low-melting chloride eutectics** (AlCl3–NaCl–KCl about 360 K; ZnCl2–NaCl–KCl about 480 K [M]) | About 1 bar | Cl-rich evaporite or volcanic settings | Lewis-acidic; free Cl⁻ is tunable | Metal-identity codes, graphite intercalation on carbon worlds, Friedel–Crafts condensation (S) | Cl abundance; hydrolysis by any water |
| **Nitrate eutectics** (Li–Na–K about 390 K [M]) | 1 bar | Arid, oxidised, lightning-rich worlds | Ionic, oxidising | Medium for POM/cluster products (E) | Burns organics above about 450 K; needs oxidising conditions |
| **Bisulfate melts** (NH4HSO4 about 420 K, KHSO4 about 480 K [M]) | 1 bar | Venus-type surfaces where H2SO4 meets alkali rock | Protic superacid melt | Like H2SO4 but ionic and hotter | Same P1/P2 problems as H2SO4 |
| **Hydroxide eutectic** (NaOH–KOH about 443 K [M]) | 1 bar | No natural setting known | Very basic | Silicate/aluminate cluster codes | No source; absorbs CO2 |
| **Polyphosphoric acid / H3PO4–H2SO4** | 315–500 K | P-rich spots (phosphide meteorites + acid) | Very viscous; dehydrating (used to make polyamides [M]) | S (condensation) | P abundance |
| **SiCl4, PCl3** | 204–331 K and 161–349 K [M] | Cl-rich, reduced volcanic worlds | Hunter c −24 and −21 (strong codes) [C] | **Fuel phase at an interface**: silylates or phosphorylates OH/NH groups and releases HCl. A dehydrating condensing agent supplied as a separate liquid [first principles] | Cl supply; reacts with every letter, so it cannot be the information phase |
| **Liquid HCl/HBr** | HCl 159–188 K at 1 bar, up to Tc about 325 K [M] | Cold volcanic worlds | ε ≈ 9; complete ion pairing (lB/r ≈ 20) [C] | Weakly basic letters as ion-pair letters | Cl abundance; dissolves into any water |
| **CS2** | 162–319 K | C + S volcanic, reduced worlds | ε 2.6; c −32 (product inhibition) [C] | Apolar, polarisable I phase | Bulk abundance; makes dithiocarbamates with amines |
| **Acetylene-bearing hydrocarbon liquid** | Above 192 K, 1.3 bar for pure C2H2 [M] | Carbon-rich worlds | Very endothermic (ΔHf +227 kJ/mol [M]) | **Solvent that is also fuel and monomer** [first principles] | Detonation if concentrated; dilute it in propane |
| **NH3-rich NH3–H2O** (x_NH3 > 0.5) | Down to about 175 K [M] | Only where water is limited | Water as helper | S, I | Unstable against contact with ice (A1) |
| **HCN-majority eutectic veins** | About 250 K [M, unverified] | Freezing HCN-bearing ponds | ε about 115 | S (HCN oligomers) | Small volumes; HCN polymerises |
| **Deep H2–He envelopes with NH3/H2O/NH4SH droplets** | 150–400 K, 1–100 bar | Giant planets, brown dwarfs | ε about 1 | Cloud-droplet compartments with strong thermal cycling | Downdrafts carry material to over 1500 K; residence time days to years [E] |
| **Dense supercritical CO2** | 300–500 K, 100–1000 bar | CO2 super-Earths (Venus at 740 K is too hot: needs a gap of 85 kJ/mol) [C] | ε about 1.5; solvent strength tunable with pressure | I (apolar), purification by pressure | Carbamates with amines; low ε |
| Liquid CO, Ar | 68–87 K | Outer bodies | Copy ceiling ≤ 34 kJ/mol [C] | Radiation chemistry only | Thermal chemistry too slow |
| Liquid white P, BCl3, boranes, liquid I2/ICl | – | – | Chemistry interesting: liquid I2 ε about 11, self-ionising [M] | – | **Abundance** (B/H about 1e-9, I/H about 3e-11 [M]); rejected on supply, not on chemistry |
| Liquid metal + NH3 interface (Na/K, or Ga with dissolved N) | – | Reduced worlds | Solvated electrons in NH3 | Energy source at an interface (X, S) | Not an information phase |

---

## 4. Missed condition combinations

| Combination | Mechanism | Fixes which problem |
|---|---|---|
| **Day–night crossing the NH3 boiling point** (tidally locked M-dwarf terminator, or a 1-bar world with 230/250 K day/night) | Evaporation lowers NH3 activity (−9 to −14 kJ/mol on condensation [C]) and concentrates monomers; re-flooding breaks unprotected strands | Energy for condensation, the concentration penalty, selection, template release |
| **Near-Tm small temperature cycles** (Titan seasons ±2–3 K [M]; diurnal or tidal) | Cooperative duplexes flip with ΔT ≈ 1 K [C] | Template release (A3) |
| **NH3/oil near a consolute point** (methylamine or nitrile co-solvent) | Phases merge by day and separate at night; γ → 0 lets droplets divide and exchange contents | Compartment division, content mixing, release |
| **Pressure cycling near the NH3 or CO2 critical point** (tides on moons, deep convection) | Solubility jumps by orders of magnitude | Release, purification, crystallisation-driven sorting |
| **Freeze–thaw of NH3 (195 K) or HCN–ice eutectics** | Eutectic veins concentrate solutes 1e2–1e4× [M] | Monomer concentration |
| **Redox gradients** (polysulfide vs Fe(III), solvated electrons at metal/NH3 contacts, lightning NOx vs reduced crust) | Drives the redox locking in proposal A | Energy; locks copies |
| **Liquid–liquid interface + photolysis** (UV on an alkane slick over NH3) | Radicals made in the apolar phase add to monomers at the interface | Low-barrier copy steps in cold liquids |
| **Radiolysis in NH3** (40K, cosmic rays) | Solvated electrons, NH2 radicals, N2H4 | Fuel at Titan-like and cold NH3 temperatures |
| **Impacts on carbon-rich worlds** | Make acetylene, HCN and cyanamide; melt pools | Feedstock bursts |
| **Thermal gradient in pores in NH3 or alkane** | Thermophoresis accumulates long strands (Baaske 2007 [M]) | Concentration, length selection |
| **Polysulfide flux / carbon interface** on a sulfur-volcanic carbon world | Crystal organisers (D) meet organic codes | Surface templating |
| **SiCl4 or PCl3 droplets on NH3 or oil** | Condensing "fuel phase"; its HCl is neutralised by NH3 to NH4Cl, which is a solvent acid catalyst | Activation energy supply |

---

## 5. Ranking challenge

The NH3/oil lead **survives, but should be re-specified as proposal C**:
- a water-poor, carbon-rich, reducing world
- NH3 evaporation cycles
- the interface as the folding and assembly site

It should not be presented as "oil keeps the genome safe". Liquid NH3 is well studied, so the novel content here is the cycling mechanism, not the solvent.

Systems that deserve design effort, in order:

1. **C. NH3 wet–dry with oil (repaired lead).** Decisive tests:
   - phase and mass balance showing an NH3-majority sea is possible (A1)
   - activated-monomer lifetime versus templated capture in NH3 at 240 K (A7)
   - one drying-cycle experiment on an amidine or aminal oligomer
2. **A. Redox-locked metal sequences in thiocyanate melts or NH3–NH4SCN.** This is the most novel candidate and has the largest margin on the user's relative rule. Decisive test: a Cr²⁺/Mn²⁺/Co²⁺ competition at a cyanometallate node, measuring the locked fraction and the residual lability of mismatches. If mismatches lock as fast as matches, it fails.
3. **B. Stereosequence code in propane/ethane at 120–200 K (replaces "Titan, weak").** Decisive test: tacticity transfer from a stereoregular template during low-temperature radical or photo-polymerisation in an alkane.
4. **Nitrile (MeCN-type) information phase against an alkane.** This is the best-scoring polar aprotic liquid not yet in SOLV (c −12 kJ/mol, error 5e-5). Decisive test: can a planetary photochemistry model make nitriles pool as a liquid (warm, N-rich Titan analogue)? If not, drop it.
5. **E/D as add-ons, not stand-alone:** cluster products and polytype organisers in polysulfide or chloride fluxes. Decisive test: a cation-patterned template changes the cluster isomer ratio.

Downgraded:
- Neat Titan methane/ethane at 94 K. Usable only with stereo/shape codes and radiation-driven steps.
- H2SO4 (tier 2, as before).
- Urea and formate melts. Good condensation media, but their own H-bond competition makes them poor code carriers (c ≈ −2 kJ/mol).

---

## 6. Quick computations

All in `/tmp/claude-0/s/494505667444/scratchpad/review2/checks.py`; output in `/tmp/claude-0/s/494505667444/scratchpad/review2/checks.out`.

1. **Copy ceiling and gap versus T.** The gap is always 13.8 RT. The coldest workable T for a given copy barrier:

   | Copy barrier (kJ/mol) | 40 | 60 | 80 | 100 |
   |---|---|---|---|---|
   | Coldest workable T (K) | 101 | 150 | 198 | 247 |

2. **Vapour pressures (Clausius–Clapeyron):**
   - ethane: 2.1 bar at 200 K, 12 bar at 250 K
   - propane: 2.1 bar at 250 K
   - NH3: 11 bar at 300 K
   - HCN: 1.1 bar at 300 K
3. **Lability contrasts:** Cr(II)/Cr(III) 31.5 RT; Co(II)/Cr(III) 27.9 RT; Fe(II)/Fe(III) 10.2 RT; Ru(II)/Ru(III) 8.5 RT. Needed: 13.8 RT.
   - Redox selectivity at 240 K: 0.2 V gives 1.3e2–1.6e4; 0.3 V gives 1.4e3–2e6 (half to full driving force in the barrier).
4. **Stereo-code error:** see the table in §1.2 B. Error threshold at ΔΔG = 4 kJ/mol: about 170 letters at 94 K and about 25 at 150 K, so ΔΔG ≥ 6–8 kJ/mol is needed at higher T.
5. **Isotope letters:** error ≈ 0.48–0.50. Reject.
6. **NH3 activity shift:** 4.6, 9.2 and 13.8 kJ/mol at a_NH3 = 0.1, 0.01 and 0.001 (240 K).
7. **NH3 in alkane (regular solution):** x = 0.05–0.17 at 200–240 K. H-bond donors lose 3–10 kJ/mol per contact at 0.3–1 M NH3.
8. **Ice liquidus:** NH3 dissolves 3.0, 4.5 and 7.9 mol of ice per mol at 200, 220 and 240 K [E, linear interpolation].
9. **NH3 photolysis:** 1 km of NH3 lost in 7.6e6–7.6e7 yr.
10. **Template release:** per-letter step of 1e-4 s at 94 K with ΔH = 15 kJ/mol; a 1000-letter strand unzips in about 110 s.
11. **Interfacial adsorption:** 0.9–9 kJ/mol per residue for γ = 5–50 mN/m.
12. **Hunter contacts in new solvents (kJ/mol):**

    | Solvent | Contact |
    |---|---|
    | MeCN | −12.2 |
    | Urea-melt proxy | −2.0 |
    | Acid proxy | −1.1 |
    | NMF proxy | −2.4 |
    | Pyridine | −10.0 |
    | SiCl4 | −23.6 |
    | PCl3 | −21.2 |
    | CS2 | −31.9 |
    | Siloxane oil | −24.6 |
    | Methylamine | +0.3 |
    | Me2O | −17.3 |

13. **Charge code:**

    | Solvent | Error | lB/r |
    |---|---|---|
    | MeCN | 2e-3 | 3.1 |
    | Formic acid | 2e-2 | – |
    | NMF | 0.29 | – |
    | NH3 at 300 K | 1.4e-6 | 6.8 (ion pairing) |

14. **Formic acid azeotrope:** x = 0.574.
15. **Activated monomer in NH3:** effective molarity needed is 0.4–40 M.

### Caveats

- Regular-solution estimates for NH3/alkane mixtures are rough, and the measured value at saturation is not in hand.
- The ice liquidus is a linear interpolation.
- Lability rates are aqua-ion values at 298 K. Ammine and cyanide complexes in NH3 or melts will differ, though the d³/low-spin d⁶ inertness is general [M].
- The HCN eutectic composition is unverified.
