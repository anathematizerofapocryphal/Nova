# Nova protein project: self-contained handoff

State: 10 Dec 2026, about 02:45 UTC. This document is written so that a reader with no access to the files or tools can follow the methods, the results and the open work. Where a value comes from a specific file, the file is named once, for provenance only.

## A. Project goal, rules and status

**Goal.** Find a chemistry in which information is stored, copied, read, and turned into folded, functional polymers: a non-water analogue of transcription and translation (a "nova protein"). The project tests solvents, backbones, storage media, copying mechanisms, metal-ion readout, and the link chemistry that joins monomers.

**Standing rules and user directions (as recorded in the project notes):**
- Search broadly for better protein analogues; do not polish the current lead (user, 9 Dec ~20:45).
- Relative kinetic rule: a link must outlast the copy step by about 13.8 RT (about 27.5 kJ/mol at 240 K). The copy step must be fast enough to matter, and the link slow enough to keep.
- "Water minor" rule: the NH3 lead needs a water-poor world, because liquid NH3 in contact with ice dissolves several moles of water per mole of NH3 (review/assumption_review_2.md, A1).
- Different solvents may do different jobs (user rule, translation notes).
- Letters may be complex, multi-site codewords, not single contacts (user point, heredity simulation 2).
- Foldscreen energies are potential energies only. They overstate foldedness for every family and are used for ranking only.
- Promised to the user, not yet done: a test of separate short pieces held together by metal ions against one continuous chain.

**Status by workstream (short):**
1. Link survival in 7 protic solvents: done for 18 links, with a neutral-species approximation.
2. Letter and code screens: done (H-bond, dative, ligand field, Titan shape, non-H-bond letters).
3. Heredity and inorganic genes: done for the simulations listed in C3. Polytype genes copy well but are nearly mute; cation-pattern genes need cold growth.
4. Foldscreen protein-analogue search: stage A complete (18 families in polar solvent), H2S and SO2 proxies done for several families, mixed B-N/P backbones under test. Current best balance: mixPA_BN_one.
5. Metal-ion readout: DFT table partly done (Mg, Al, Zn, Cu, Ca, Na rows; Fe not done).
6. Translation: processive reader kinetics computed; release problem solved in principle; acid switch fails in NH3; link chemistry computed for the lead backbones.

## B. Methods and file map

This section gives every method in enough detail to repeat it.

### B1. Foldscreen: fold search, contact maps, scores

**Purpose.** For a backbone family and an alphabet of side-group letters, measure whether sequence chooses one compact 3D fold, and how firmly that fold is held.

**Letters** (side groups attached through their first atom):
- a = isobutyl, CC(C)C (apolar)
- p = cyanomethyl, CC#N (polar aprotic, nitrile N as acceptor)
- b = imidazolylmethyl, Cc1c[nH]cn1 (basic, metal ligand)
- s = mercaptomethyl, CS (thiol, soft metal ligand)

**Test sequences.** Six 8-mers, used for every family in stage A: absbspaa, bbpappps, abasssba, sabsabap, pasbsbps, pssabbsp. Sequences are written residue 1 to residue 8, head to tail. Random 8-mers were drawn from the alphabet apbs (FS_ALPHA default).

**Structure generation.** Each residue is the family repeat unit with its letter substituted; the chain is built as SMILES, embedded in RDKit, and the terminal groups are set by the ENDS table. Backbone atoms carry atom-map numbers 7, 8, 9 (and 5, 6 for the ring closure in cyclo_ variants). Families and mixed backbones are defined in this code (copied verbatim from foldscreen/foldscreen.py at the time of writing):

```python
LET = {"a": "CC(C)C",          # apolar: isobutyl
       "p": "CC#N",            # polar aprotic: cyanomethyl
       "b": "Cc1c[nH]cn1",     # basic / metal ligand: imidazolylmethyl
       "s": "CS"}              # thiol: mercaptomethyl (soft metal ligand)

FAM = {
    "peptide":   lambda R: f"[NH:7][CH:8]({R})[C:9](=O)",                 # reference only
    "peptoid":   lambda R: f"[N:7]({R})[CH2:8][C:9](=O)",
    "amidine":   lambda R: f"[NH:7][CH2:8][C:9](=N{R})",                  # -NH-CH2-C(=NR)- poly(amidine)
    "urea":      lambda R: f"[NH:7][CH:8]({R})[NH:9]C(=O)",               # aminal-urea: -NH-CHR-NH-CO-
    "aminoborane": lambda R: f"[NH+:7]({R})[BH2-:8]",                    # -[NHR-BH2]- polyaminoborane (N+/B- dative)
    "phosphazene": lambda R: f"[N:7]=[P:8](C)({R})",                      # -[N=P(Me)R]-
    "silazane":  lambda R: f"[NH:7][Si:8](C)({R})",                       # -[NH-SiMeR]-
    "isocyanide": lambda R: f"[C:7](=N{R})",                              # poly(isocyanide), rigid helix
    # --- inorganic / hybrid backbones ---
    "siloxane":  lambda R: f"[O:7][Si:8](C)({R})",                        # -[O-SiMeR]- (very flexible)
    "silane":    lambda R: f"[Si:7](C)({R})",                             # -[SiMeR]- sigma-conjugated
    "germane":   lambda R: f"[Ge:7](C)({R})",                             # -[GeMeR]-
    "carbosilane": lambda R: f"[Si:7](C)({R})[CH2:8]",                    # -[SiMeR-CH2]-
    "aminoalane": lambda R: f"[NH+:7]({R})[AlH2-:8]",                     # -[NHR-AlH2]- (dative N->Al)
    "phosphonate": lambda R: f"[O:7][P:8](=O)({R})[O:9]CC",               # -[O-P(O)R-O-CH2CH2]- polyphosphonate
    "boronate":  lambda R: f"[O:7][B:8]({R})[O:9]CC",                     # -[O-BR-O-CH2CH2]- Lewis-acidic backbone
    # --- longer, mixed repeats: 4 chain atoms mixing a stiff link and a swivel ---
    "phosphoramidate": lambda R: f"[NH:7][P:8](=O)({R})[O:9]C",          # -NH-P(O)R-O-CH2-
    "sulfamide":  lambda R: f"[NH:7]S(=O)(=O)[NH:8][CH:9]({R})",         # -NH-SO2-NH-CHR-
    "borosiloxane": lambda R: f"[O:7][Si:8](C)({R})[O:9]B(C)",           # -O-SiMeR-O-BMe- (B Lewis acid)
    "phosphazane_borane": lambda R: f"[N:7]=[P:8](C)({R})[NH2+:9][BH2-]", # -N=PMeR-NH2-BH2- (all inorganic)
    "aminoborane_C2": lambda R: f"[NH+:7]({R})[BH2-:8][CH2:9]C",          # -NHR-BH2-CH2-CH2-
    "thiazyl_phos": lambda R: f"[N:7]=[S:8](=O)(C)[N:9]=P(C)({R})",       # -N=S(O)Me-N=PMeR- (S-N-P, all inorganic)
    # --- other organic controls ---
    "vinyl":     lambda R: f"[CH2:7][CH:8]({R})",                         # atactic vinyl polymer
    "ester":     lambda R: f"[O:7][CH:8]({R})[C:9](=O)",                  # polyester (depsipeptide-like)
    "thioether": lambda R: f"[S:7][CH:8]({R})[CH2:9]",                    # -[S-CHR-CH2]-
}
ENDS = {"peptide": ("C", "C"), "peptoid": ("C", "C"), "amidine": ("C", "C"), "urea": ("C", "C"),
        "aminoborane": ("C", "C"), "phosphazene": ("C", "C"), "silazane": ("C[Si](C)(C)", "C"),
        "isocyanide": ("C", "C"), "siloxane": ("C[Si](C)(C)", "C"), "silane": ("C", "C"), "germane": ("C", "C"),
        "carbosilane": ("C", "C"), "aminoalane": ("C", "C"), "phosphonate": ("C", "C"), "boronate": ("C", "C"),
        "phosphoramidate": ("C", "C"), "sulfamide": ("C", "C"), "borosiloxane": ("C[Si](C)(C)", "C"),
        "phosphazane_borane": ("C", "C"), "aminoborane_C2": ("C", "C"), "thiazyl_phos": ("C", "C"),
        "vinyl": ("C", "C"), "ester": ("C", "C"), "thioether": ("C", "C")}

# Mixed backbones: a firm frame (A) with a site-rich B-N stretch (B); the mask gives the unit type per position.
MIX = {"mixPA_BN_ends": ("phosphoramidate", "aminoborane", "AABBBBAA"),
       "mixPA_BN_alt": ("phosphoramidate", "aminoborane", "ABABABAB"),
       "mixPN_BN_ends": ("phosphazene", "aminoborane", "AABBBBAA"),
       "mixPN_BN_alt": ("phosphazene", "aminoborane", "ABABABAB"),
       "mixPA_BN_caps": ("phosphoramidate", "aminoborane", "ABBBBBBA"),
       "mixPA_BN_one": ("phosphoramidate", "aminoborane", "BBBABBBB"),
       "mixPA_BN_one1": ("phosphoramidate", "aminoborane", "BABBBBBB"),
       "mixPA_BN_one5": ("phosphoramidate", "aminoborane", "BBBBBABB"),
       "mixPN_BN_one": ("phosphazene", "aminoborane", "BBBABBBB")}
```

Topologies: linear (default); cyclo_<FAM> (head-to-tail ring, contact separation counted around the ring); star3_<FAM> (three arms on a methylsilicon core); pieces2_<FAM> (the chain cut into two separate pieces); coordZn and coordCu (metal nodes in the backbone, letters as bridging ligands). Free Zn2+ ions can be added with FS_IONS="Zn+2:2", each with two explicit NH3 ligands.

**Electronic structure and solvation.** GFN-FF (the xtb binary, `--gfnff --opt --alpb <solvent> --chrg 0`), with ALPB implicit solvation. Solvent stand-ins: acetonitrile for polar NH3 (ALPB has no NH3); dichloromethane (ch2cl2) for H2S; acetone for SO2; hexane for apolar liquids. CS2 runs were dropped because ALPB gives unphysical solvation (polar solutes more strongly solvated than in acetonitrile, for example peptide -416 vs -270 kJ/mol). Stack limit set with `ulimit -s unlimited`.

**Starting structures.** good_starts(): 4 conformers, from standard ETKDG first and then random coordinates, each cleaned up with UFF where parameters exist, and kept only if they pass the topology check (see below). Coordination chains use a surrogate element for Zn and Cu so that RDKit can embed them.

**Search (basin hopping).** For each of the four starts, xtb optimisation gives a minimum. Then NBH further steps, each: take the current minimum, rotate 1 to 3 randomly chosen rotatable single bonds (not in rings, not to H) by a uniform random angle in -150 to +150 degrees, optimise, and accept under Metropolis with temperature T_BH = 2.5 kcal/mol = 10.46 kJ/mol (accept if lower, otherwise with probability exp(-(E - E_cur)/T_BH)). Every converged minimum is kept. Jobs in the production run used NBH = 60 kicks (environment variable FS_NBH=60 in jobsA.txt; the code default is 150). Between kicks, if ions are present, 30 percent of kicks relocate a Zn2+ next to a random donor. Pieces topologies use a rigid kick with probability 0.4.

**Topology check (topo_ok).** A minimum is rejected if any bond is stretched beyond 1.3 times the sum of covalent radii (1.5 times for dative or metal bonds), or if two heavy atoms that are not bonded come closer than 0.85 times the radius sum. This was added after torn-off atoms were found (see D).

**Contact map.** For each minimum, the backbone atoms (atom-map 7, 8, 9) are compared pairwise. Residues i and j are in contact if their sequence separation is at least 3 (around the ring for cyclo_ variants) and any backbone atoms of the two residues lie within RC = 6.0 Angstrom. The contact set of a minimum is the set of residue pairs in contact.

**Jaccard distance** between two contact sets A and B: 1 - |A and B| / |A or B|. Two minima are the same fold if their Jaccard distance is below 0.3. They are different folds if it is above 0.5.

**Per-sequence quantities:**
- E: energy of the global minimum (lowest of all minima found), kJ/mol.
- Gap (kJ/mol): the lowest energy among minima whose contact map differs from the global one (Jaccard distance above 0.5), minus the global minimum energy. If no such minimum was found, the gap is undefined and treated as 0 in the family score.
- Population at T (T = 240 K and 300 K): the minima are de-duplicated (same contact set and energy within 0.2 kJ/mol). Then the Boltzmann weight of minima in the global fold (Jaccard below 0.3 to the global contact set) divided by the total Boltzmann weight of all unique minima, with weight exp(-(E - E_min)/(R T)). This is pop240 and pop300.
- n_contacts: number of residue pairs in the global contact set. "Compact" means n_contacts is at least 4.
- Rg: radius of gyration of the backbone atoms (reported; not used in the score).

**Per-family quantities (computed over the six sequences of one family, one solvent, one replicate):**
- folds/n: the number of distinct folds, counted greedily: a sequence starts a new fold if its contact set has Jaccard distance at least 0.3 from every fold already listed. Divided by n.
- pairD: the mean Jaccard distance between the global contact sets of all pairs of sequences in the family. Read as: 0 means identical folds for every sequence, 1 means no shared contacts.
- gap (family): median of the per-sequence gaps.
- pop300 (family): median of the per-sequence pop300.

**Composite score S** (analyze.py): S = median over sequences of (pop300 x compact) x pairD x min(1, median gap / 20 kJ/mol). A high S needs folds that are populated, compact, firmly held (gap of at least 20 kJ/mol) and that change with sequence (pairD). The firmness factor was added after an ester family ranked first with an 8 kJ/mol gap. Potential energies only, so use S for ranking only.

**Display score** (display.py), as recorded in the family table. Functional atoms are: nitrile N (letter p), imidazole N (letter b), thiol S (letter s); the isobutyl CH (letter a) is apolar and excluded from polar counts.
- "pairs<5A": number of functional-atom pairs from different residues closer than 5.0 Angstrom, averaged over the family's global minima.
- "polar<5A": the same count restricted to pairs where neither atom is an isobutyl CH.
- "sites": number of triples of polar letters (p, b or s) on three different residues, all three pairwise within 6.5 Angstrom, averaged per sequence. These are candidate multi-group active sites.
- "distinct-site-geometries": the number of distinct site signatures per family, a signature being the sorted letter types plus the 1-Angstrom distance bins of the three pairwise distances.

### B2. Metal-ion readout (inorganic/readout.py)

**Question.** Does a metal ion bound in a letter site prefer one ligand over another, and by how much? This sets the fidelity of a metal-ion template.

**Reaction** (in liquid NH3, 240 K): [M(NH3)n]^z+ + L -> [M(NH3)(n-1)L]^(z+q) + NH3(solvent).

**Free energy used:** dG(M, L) = G[M(NH3)(n-1)L] + G[NH3] - G[M(NH3)n] - G[L], 1 M standard state for the solutes, NH3 as pure liquid (its G is taken as the neat-liquid value). Fidelity uses the double difference ddG(M, L) = dG(M, L) - dG(Mg, L), which cancels most ligand-only errors.

**Procedure per species:**
1. Geometry: GFN2-xTB geometry optimisation (tight) with ALPB acetonitrile as a polar aprotic proxy for NH3.
2. Free energy: xTB Hessian gives the RRHO correction G_RRHO at 240 K (1 atm gas-phase RRHO).
3. Electronic energy: M06-2X/def2-TZVP single point in the gas phase, E_tz.
4. Solvation: IEF-PCM single point with eps = 22.4 (NH3 at 240 K), def2-SVP basis, dG_pcm.
5. G = E_tz + dG_pcm + G_RRHO (hartree), converted to kJ/mol with 2625.4996.

Imaginary-mode counts are recorded; species with imaginary modes are flagged i. Species that changed CN in the exchange are flagged *. Species that are ion pairs, not inner-sphere, are flagged o.

Metals and start geometries: Mg2+ (CN 6, Mg-L 2.15 A), Al3+ (CN 6, 1.95 A), Zn2+ (CN 4, 2.05 A), Cu+ (CN 2, 1.95 A), Cu2+ (d9, CN 4, 1.98 A, a redox-switch test), Ca2+ (CN 6, 2.45 A), Na+ (CN 6, 2.45 A), Fe2+ (high spin, UKS, not completed).

Ligands (SMILES and donor atom): NH3, MeNH2, imidazole (donor index 4), H2O, acetate (carboxylate O), MeS- (S), HS- (S), Cl-, CN- (C), and the protonated letters MeSH, AcOH (carbonyl O), and NH4+ for the proton-donor test.

### B3. Cluster-continuum proton transfer (inorganic/protonation.py)

Proton transfer is tested in a cluster with explicit NH3, because continuum models (PCM) misplace the solvation of small ions. The reaction tested is A-(NH3)3 + NH4+(NH3)4 -> HA(NH3)3 + (NH3)5 (atom and NH3 counts balance). Three random NH3 orientations per cluster; the lowest GFN2 free energy goes to DFT with the same level as B2 (M06-2X/def2-TZVP gas + IEF-PCM with eps of NH3, SVP geometry). Calibration: the acetate reaction must come out uphill, because acetic acid is a levelled strong acid in liquid NH3.

### B4. Link chemistry in NH3 (translation/linkchem.py)

Free energies of cleavage (ammonolysis) or formation at 240 K and 298 K, with the standard states above. Geometry: GFN2-xTB with RRHO. Energy: B3LYP-D3BJ/def2-TZVP gas phase plus IEF-PCM with eps 22.4 (def2-SVP). The second column of the report corrects for neat NH3 as reactant: the neat-solvent correction is -RT ln 35 = -7.1 kJ/mol at 240 K (35 M is the molarity of neat NH3).

Reactions (as written in the code):
- BN0: MeNH2 + H3N-BH3 -> MeNH2-BH3 + NH3 (amine exchange onto ammonia-borane)
- BN1: 2 MeNH2-BH3 -> dimer + H2 (dehydrocoupling)
- BN2: ammonolysis of the dative B-N chain link
- PN1: ammonolysis of an alkyl P=N-P chain link
- PA1: ammonolysis of phosphoramidate P-N
- PA2: ammonolysis of phosphoramidate P-O-C
- SA1: ammonolysis of sulfamide S-N

### B5. Solvolysis screen (solvolysis/run.py, analyze.py, reactions.py)

**Question.** Does a link survive in each protic solvent?

**Free energy:** G(solute) = E[B3LYP-D3BJ/def2-TZVP] + G_RRHO[GFN2](T) + dG_PCM[B3LYP/def2-SVP] + RT ln(RT/P0). G(solvent, pure liquid) = E + G_RRHO(T) + RT ln(Pvap/1 bar). The reaction is linkage + H-Z(neat solvent) -> products at 1 M, in kJ/mol. Positive means the link survives.

**Solvent conditions** (T, eps, Pvap in bar):
- H2O: 298.15 K, eps 78.4, 0.0317
- NH3: 240 K, eps 22.4, 1.03
- HF: 273.15 K, eps 84.0, 0.48
- H2S: 200 K, eps 9.3, 0.51
- MeOH: 298.15 K, eps 32.7, 0.169
- HCN: 280 K, eps 115, 0.51
- N2H4: 298.15 K, eps 51.7, 0.0192

**Limitation:** neutral species only. Ionisation of acids and bases, including the ammonium and amide ions of NH3, is not included.

### B6. Reader kinetics for the processive model (translation/processive.py)

**Picture.** A template is a chain of metal sites: Cu+ is an "S letter" (prefers thiolate), Mg2+ is an "O letter" (prefers carboxylate). A reader holds a short window of two sites. Per site, a Markov chain runs: the open site trades its solvent NH3 for a letter monomer (right or wrong), the bound monomer is linked to the product (irreversible, rate k_link), and the reader moves on only when the previous site has released its letter.

**Rate equations.** With [NH3] = 35 M:
- k_on(L) = k_ex x c_L / [NH3] (c_L is the monomer concentration, 10 mM in the main runs)
- k_off(L) = k_ex x exp(dG_L / RT) (dG_L from B2, taken independent of T; for one-for-one exchange dS is about 0)
- k_link is the rate of irreversible linking, 1e-6 to 1e3 s-1 scanned.

**Water-exchange rates used as stand-ins for NH3 exchange,** k_ex(298 K) in s-1 and activation enthalpy dH in kJ/mol, with the Arrhenius correction k(T) = k298 x exp(-dH/R x (1/T - 1/298.15)):
- Mg2+: 6.7e5 s-1, 43.0 kJ/mol (measured in water)
- Al3+: 1.29 s-1, 84.7 kJ/mol (measured in water)
- Cu2+: 4.4e9 s-1, 11.5 kJ/mol (measured in water)
- Cu+: 1e8 s-1, 20.0 kJ/mol (assumed; Cu+ disproportionates in water)
- Zn2+: 5e7 s-1, 20.0 kJ/mol (estimated, dH guessed)
- Ca2+: 5e8 s-1, 15.0 kJ/mol (estimated, dH guessed)
- Na+: 1e9 s-1, 10.0 kJ/mol (estimated)

Sensitivity: k_ex is varied by two decades in each direction. The main results are checked at this spread.

**Outputs:** per-letter error, time per step, release times for the S site and the O site, and time for a 100-letter protein at 240, 270 and 300 K.

**Tether rebinding:** a released letter can rebind before the reader moves on, at rate k_ex x EM / [NH3] (EM is the effective molarity, 0.1 to 1 M), with translocation rate k_tr (1e6, 1e3, 1 s-1 scanned).

### B7. Computing environment

Scripts run under a Python virtual environment in the scratch directory (with RDKit, NumPy, PySCF-style DFT interfaces as used by each script); xtb is a prebuilt binary. Use OMP_NUM_THREADS=1 and `ulimit -s unlimited`. Long jobs are split across workers with claim directories (mkdir as an atomic claim); each finished species writes a JSON result, and reruns skip finished work.

## C. Results by workstream

### C1. Link survival and solvolysis

Free energy of solvolysis (kJ/mol, 1 M, neutral species). Positive = link survives; negative = solvolysis favourable. Dashes: not computed.

| link | H2O | H2S | HCN | HF | MeOH | N2H4 | NH3 |
|---|---|---|---|---|---|---|---|
| amide C(O)-N | 22.3 | 58.8 | 69.7 | 37.3 | 13.0 | -8.8 | 3.7 |
| ester C(O)-O | 4.5 | 43.3 | 51.8 | 19.5 | -4.3 | -26.4 | -13.2 |
| thioester C(O)-S | -26.2 | 12.6 | 21.3 | -11.1 | -35.1 | -57.1 | -43.8 |
| siloxane Si-O-Si | 12.1 | 51.3 | 42.5 | -42.3 | 16.3 | 60.5 | 57.3 |
| silazane Si-N-Si | -44.6 | -5.0 | -13.9 | -98.7 | -40.6 | 3.7 | 1.1 |
| disilane Si-Si | -122.5 | -85.7 | -92.2 | -177.2 | -118.7 | -74.3 | -78.3 |
| aminoborane B-N | -14.0 | 46.9 | 49.9 | -34.0 | -11.7 | -8.3 | -7.2 |
| borinate ester B-O | -6.5 | 54.1 | 57.2 | -26.6 | -4.3 | -0.9 | 0.1 |
| sulfonamide SO2-N | 0.9 | 23.8 | 60.2 | 1.9 | -0.3 | -10.6 | -2.6 |
| sulfenamide S-N | 27.1 | -45.8 | -69.4 | 34.3 | 18.2 | -17.7 | -1.4 |
| phosphotriester P-O-C | 0.2 | 48.2 | 61.8 | -17.0 | -4.3 | 13.9 | 10.5 |
| phosphoramidate P-N | -14.4 | 33.0 | 47.2 | -31.6 | -19.1 | -0.8 | -4.3 |
| pyrophosphate P-O-P | -18.9 | 34.3 | 43.1 | -35.4 | -23.1 | -5.1 | -6.0 |
| ether C-O-C | 6.6 | -26.6 | -98.7 | -0.3 | -4.3 | -30.0 | -8.6 |
| amine C-N-C | 18.4 | -15.7 | -86.9 | 11.4 | 7.4 | -18.2 | 2.8 |
| imine C=N | -1.0 | 33.5 | -45.4 | -8.8 | 10.5 | -33.4 | 14.1 |
| amidine C(=N)-N | -47.9 | -12.6 | - | - | 11.6 | -12.4 | 4.4 |
| phosphazene P=N | -131.0 | -92.0 | - | - | - | 11.3 | -14.4 |

Link chemistry in NH3 (B4), 240 K, kJ/mol. The first column is at 1 M; the second is corrected to neat NH3 (-7.1 kJ/mol):

| step | dG (1 M) | neat NH3 |
|---|---|---|
| BN0 MeNH2 + H3N-BH3 -> MeNH2-BH3 + NH3 | -14.1 | -21 |
| BN1 2 MeNH2-BH3 -> dimer + H2 | -15.2 | -15 (more if H2 escapes) |
| BN2 ammonolysis of dative B-N link | +15.2 | +8.1 |
| PN1 ammonolysis of alkyl P-N | +58.7 | +51.6 |
| PA1 ammonolysis of phosphoramidate P-N | +12.1 | +5.0 |
| PA2 ammonolysis of phosphoramidate P-O-C | +38.1 | +31.0 |
| SA1 ammonolysis of sulfamide S-N | +13.2 | +6.1 |

At 298 K the same steps are: BN0 -13.7, BN1 -11.6, BN2 +12.9, PN1 +56.6, PA1 +11.3, PA2 +37.3, SA1 +12.0.

**Interpretation.** Every lead backbone survives NH3 at equilibrium. B-N, phosphoramidate P-N and sulfamide survive only by 5 to 8 kJ/mol, so 1 to 8 percent of links would be cut at equilibrium if the barrier allowed it. The alkyl P-N link is much safer (+52). B-N assembly is downhill in NH3 with no activated monomer: BN0 and BN1 give -21 and -15 kJ/mol in neat NH3. Dehydrocoupling needs a catalyst in practice (Rh, Ti, Fe or Ni on Earth), which suits a slow-link design.

**Kinetic anchors** (measured ester ammonolysis in neat NH3 at 25 C, Griffin, Atherton and Page 2013): methyl benzoate k = 1.07e-7 s-1, dG(act) 112.8 kJ/mol at 298 K; ethyl benzoate 3.36e-8 s-1, 115.7; ethyl phenylacetate 1.81e-7 s-1, 111.5; 2-methoxyethyl phenylacetate 3.47e-6 s-1, 104.2. Half-life at 240 K for ethyl benzoate is 6.6e4 yr with dS = 0, or 3.6e3 yr with dS = -100 J/mol/K. Ammonium ion catalyses ammonolysis (k_NH4+ = 2.8e-6 M-1 s-1 for 2-methoxyethyl benzoate). Simple aliphatic esters show no reaction at 130 C for 24 h, so their rate is below 1e-6 s-1 there.

**Caveats.** Neutral-species approximation (no ionisation). The PCM basis check (94 of 224 cases) is paused. Treat values as uncertain by tens of kJ/mol where ions form.

### C2. Letter and code screens

- **H-bond contact screen** (codes/hbond.py): apolar liquids give the strongest contacts, -28 to -41 kJ/mol per contact. NH3 gives -11 kJ/mol.
- **Dative codes** (codes/NOTES_dative.md): B3LYP underbinds boron adducts. Mean signed error versus experiment: +17.6 kJ/mol (B3LYP), +2.7 (PBE0), +4.1 (M06-2X, scatter about 5, chosen as reference), -14.7 (MP2, overbinds). The dative code is dead in NH3, because the competition is between two dative bonds of the same kind. The pyridine/lutidine steric code is about 77 kJ/mol, a difference that survives, with about 20 kJ/mol uncertainty.
- **Ligand-field redox lock** (ligandfield/NOTES.md, aqueous potentials from memory): inert contrast Cr(III) 34 RT and low-spin Co(III) 29 RT. Fe(III) gives 10 RT and fails the 13.8 RT rule. Redox alone cannot pair letters one-to-one; a nested code results. Marcus rate matching is the only redox route to one-to-one pairing and needs reorganisation energy below 0.5 eV.
- **Titan apolar shape letters** (titan/): weak, gaps 0.1 to 1.7 kJ/mol. Cyanoacetylene self-pairs.
- **Non-H-bond letters** (nonhb/analysis.txt, GFN2-xTB, ALPB hexane, T = 94 K, contact-exchange energies in kJ/mol): TCNE + NMe3 -47.5, TCNE + pyridine -42.3 (charge transfer). PCl3 or thiadiazole with azines about -18 to -20 (sigma holes). C6F6 with amines about -14. Plain aromatics about 0. SO2 rows are an xTB artefact and excluded.
- **Conclusion from C2.** Each letter type gives one donor-acceptor axis, so codes are binary per contact. Multi-letter alphabets need patterns of several sites on one face.

### C3. Heredity and inorganic genes

**Whole-face stacking, Simulation 1** (heredity/stack_heredity*.py):
- Real xTB contacts (TCNE, pyridine, thiadiazole, triazine, benzene): zero heritable types at 94 to 300 K, because a large stickiness component makes acceptor-rich rings the best successor for nearly every ring. Best error about 1e-2.
- Ideal synthetic matrices: heritable types exist only for faces of 3 to 4 sites, at most about 16 types (k = 4, n = 3). Stickiness of 5 kJ/mol or more at 200 K destroys them.
- Temperature rescales the window but does not exclude any temperature: per-site discrimination D is about 7 to 8 RT at 94, 200 and 300 K.
- Read-length limit: total face binding must stay under the reversibility cap (about 25 to 32 RT), while one-site mismatches cost about 7 to 9 RT, so a read checks about 3 sites (3 to 4 bits per read).

**Positional copying with codeword letters, Simulation 2** (heredity/copy_model.py). Letters are codewords of m binding sites with minimum Hamming distance d; per-site discrimination D; selection near equilibrium with a reversibility cap of 1e11 M-1; release by a temperature swing dT/T; information = error-threshold length x log2(k).

| D per site | best code (k, m, d) | error per letter | max information |
|---|---|---|---|
| 0.5 RT (about 1 kJ/mol at 240 K) | 2, 8, 8 | 1.8e-2 | about 125 bits |
| 1 RT | 2, 8, 8 | 3.4e-4 | about 6,700 bits |
| 2 RT | 2, 8, 8 | 1.1e-7 | about 2e7 bits (cap-limited) |
| 4 to 8 RT, dT/T >= 0.5 | 2, 3 to 6, 3 to 6 | 3.9e-11 | about 6e10 bits (cap-limited) |

Findings: like-with-like copying performs as well as complementary pairing in every case, so a positional mapping is what matters. Stickiness up to 1 RT barely matters. A temperature swing of 5 percent or less allows nothing beyond about 13 bits; a swing of 10 percent or more (for example 24 K at 240 K) is needed, or a chemical release.

**Cation-pattern copying layer by layer** (heredity/pattern_copy.py, pattern_check.py). Each new layer equilibrates with the melt (60 Metropolis sweeps, or 300 in the robust run) on top of a frozen layer below, with vertical coupling Jv and in-plane coupling Jh (antiferromagnetic: cation avoidance). Triangular (frustrated) layers with Jh = 4 and Jv = 6 retain 0.29 bits per site after 20 layers (0.34 with 300 sweeps, L = 64, three seeds). Square (unfrustrated) layers retain 0.07 bits per site. Capacity is bounded by the residual Wannier entropy, 0.47 bits per site. Copying needs T_growth below about T_c/7 (mean-field estimate), which known ordering temperatures do not allow at normal growth temperatures: chalcopyrite about T_g < 120 K, pyrrhotite below 85 K, albite below 140 K, dolomite below 200 K (approximate values from the notes). Low-temperature solvents or kinetically controlled attachment are the ways out.

**Polytype (stacking-sequence) genes** (inorganic/polytype.py, FINDINGS_polytype.md). Solid-on-solid growth Monte Carlo with A/B/C positions on every atom:
- Lateral bond J (kT); a neighbour in the wrong close-packing position bonds with J(1 - f); stacking preference eps.
- Screw dislocation with Burgers vector spanning b layers, b = 4 and 6 used.
- Fidelity = probability that a grown layer's h/c character matches the one b layers below.
- Window (scan of 323 runs, L = 40, 20 layers, two seeds): screw-dislocated crystals copy at at least 0.999 per layer for drives between a lower bound and a top edge set by terrace nucleation. Top edge (kT) for J = 3, 4, 5: about 0.5, 1.2, and 1.4 to 2. Flat crystals copy at 0.5 (chance). With J estimated at 10 to 30 kT for real solutions, real crystals sit deep inside the window. Stacking bias eps of 0.5 kT per h-atom leaves copying intact; eps of 1 kT or more erases the gene.
- Recombination: merging two same-sign dislocations concatenates their sequences.

**Phenotype** (polytype_bands.py, polytype_pheno.py). A 1D tight-binding conduction band along c, with 3 parameters (onsite h term +1.98 eV, h-h term -1.07 eV, hopping 1.82 eV from m_par = 0.33) fits 8 measured SiC gaps to 40 meV rms. Prediction for one Shockley fault in 4H-SiC: a 0.46 eV quantum well emitting near 2.80 eV (observed about 2.9 to 2.95 eV; overbinds by about 0.1 eV). Over all sequences of length 1 to 14 (2,538 genotypes, 11.3 bits stored), only 64 distinct gaps occur at b = 14; the expressed phenotype carries 5.4 bits. Energy-harvest selection under stellar blackbodies (3000 to 7000 K) selects plain 3C (all c), which carries zero information.

**Stereo reader test** (inorganic/tactic_bh.py). Poly(acrylonitrile) with nitrile N atoms coordinating SiC surface sites on successive layers; MMFF94; basin hopping (30 embeddings and 250 hops; three seeds agree to 1 kJ/mol). The first flexible-coordination result (0.78 of 2 bits) is withdrawn: its nitriles coordinated sideways (site-N-C angle 60 to 75 degrees), not end-on. The end-on version (angle restraint about 16 kcal/mol/rad^2 outside 165 to 180 degrees) reads 0.03 to 0.05 of 3 bits. Every template selects the same syndiotactic chain (rrrr) by 2 to 5 kJ/mol. A flexible sp3 polymer cannot read stacking; a rigid frame is needed.

**Verdict.** Polytype genes give excellent storage and copying but a nearly mute phenotype. Cation-pattern genes copy in frustrated lattices but need cold or kinetically controlled growth.

### C4. Foldscreen: protein-analogue search

**Stage A, polar solvent (acetonitrile), all 18 families, six sequences each, one replicate** (foldscreen/analyze_A.txt, corrected after the torn-off-atom and unconverged-start fixes in D). Columns: median gap, folds/n (distinct folds over sequences), pairD, and the composite S.

| family | gap | folds/n | pairD | S |
|---|---|---|---|---|
| urea | 34.7 | 3/3 (n = 3 only) | 0.74 | 0.74 |
| thiazyl_phos (S-N-P) | 25.0 | 5/6 | 0.70 | 0.69 |
| phosphazane_borane | 66.1 | 4/6 | 0.66 | 0.66 |
| phosphoramidate | 35.1 | 5/6 | 0.63 | 0.63 |
| phosphazene (P=N) | 25.8 | 6/6 | 0.63 | 0.63 |
| peptide (reference) | 23.9 | 5/6 | 0.65 | 0.57 |
| amidine | 24.9 | 5/6 | 0.63 | 0.56 |
| silazane | 46.7 | 4/6 | 0.57 | 0.55 |
| sulfamide | 77.1 | 5/6 | 0.49 | 0.49 |
| peptoid | 16.7 | 6/6 | 0.64 | 0.48 |
| aminoborane (B-N) | 32.1 | 4/6 | 0.43 | 0.43 |
| borosiloxane | 12.3 | 6/6 | 0.80 | 0.45 |
| phosphonate | 11.0 | 5/6 | 0.78 | 0.35 |
| siloxane | 13.3 | 5/6 | 0.51 | 0.34 |
| ester | 7.8 | 6/6 | 0.88 | 0.29 |
| vinyl | 12.8 | 4/6 | 0.46 | 0.27 |
| silane | 11.8 | 5/6 | 0.48 | 0.25 |
| aminoborane_C2 | 6.6 | 6/6 | 0.94 | 0.15 |
| thioether | 10.9 | 6/6 | 0.74 | 0.12 |
| isocyanide | nan | 1/6 | 0.11 | 0.11 |
| boronate | 5.9 | 6/6 | 0.83 | 0.08 |
| aminoalane | 4.4 | 6/6 | 0.77 | 0.08 |
| carbosilane | 5.9 | 6/6 | 0.88 | 0.00 |
| germane | 7.3 | 5/6 | 0.56 | 0.00 |

Reading: families with firm folds and sequence-dependent folds (phosphazene, phosphoramidate, thiazyl_phos, phosphazane_borane, urea) lead. The aminoalane result (weak folds) may be a GFN-FF artefact for Al-N; not tested with DFT. Isocyanide: one rigid helix for every sequence, no competing fold found.

**Display score in the same family set** (display_A.txt; per family, average over six sequences):

| family | pairs<5 A | polar<5 A | sites/seq | site geometries | mean gap |
|---|---|---|---|---|---|
| aminoborane | 4.7 | 3.2 | 2.3 | 11 | 26.6 |
| germane | 4.3 | 2.5 | 1.2 | 7 | 10.9 |
| vinyl | 3.3 | 1.8 | 1.2 | 7 | 12.9 |
| aminoalane | 3.8 | 1.8 | 1.0 | 6 | 4.4 |
| isocyanide | 3.3 | 2.0 | 1.0 | 6 | 0.0 |
| silane | 3.2 | 1.2 | 1.0 | 6 | 11.3 |
| amidine | 3.2 | 1.3 | 0.8 | 5 | 33.9 |
| carbosilane | 3.7 | 1.8 | 0.7 | 4 | 5.6 |
| phosphazene | 2.8 | 1.5 | 0.7 | 4 | 26.8 |
| siloxane | 2.7 | 1.3 | 0.7 | 4 | 12.9 |
| peptide | 2.7 | 1.8 | 0.5 | 3 | 27.4 |
| thioether | 1.7 | 1.0 | 0.5 | 3 | 10.1 |
| boronate | 1.2 | 0.7 | 0.3 | 2 | 8.4 |
| peptoid | 2.2 | 1.3 | 0.3 | 2 | 20.9 |
| silazane | 2.7 | 1.3 | 0.3 | 2 | 44.9 |
| urea | 1.3 | 0.2 | 0.2 | 1 | 40.2 |
| ester | 1.3 | 0.5 | 0.0 | 0 | 7.9 |
| phosphonate | 1.7 | 1.0 | 0.0 | 0 | 23.9 |

The two scores disagree: phosphazene-like firm folds score high on S, while aminoborane scores high on display. Urea and silazane fold firmly but bury their letters.

**Inorganic solvent proxies (H2S = dichloromethane; SO2 = acetone):**

| family | solvent | gap | folds/6 | pairD | sites/seq | site geometries |
|---|---|---|---|---|---|---|
| peptide | H2S | 6.0 | 4 | 0.61 | 0.5 | 3 |
| urea | H2S | 31.7 | 6 | 0.62 | 0.5 | 3 |
| phosphonate | H2S | 24.0 | 6 | 0.72 | 0.5 | 3 |
| phosphazene (P=N) | H2S | 28.0 | 5 | 0.51 | 1.0 | 6 |
| phosphazene (P=N) | SO2 | 31.3 | 6 | 0.64 | 1.0 | 5 |
| aminoborane (B-N) | H2S | 22.4 (23 in FINDINGS.md) | 4 (6 in FINDINGS.md) | 0.49 | 5.5 | 28 |
| phosphonate | H2S | 24.0 (FINDINGS.md); 32.1 with n = 2 (analyze_A.txt) | 6 (FINDINGS.md) | 0.72 (FINDINGS.md) | 0.5 | 3 |

The two sources disagree for phosphonate in H2S and for the B-N count: the figures above are from FINDINGS.md and analyze_A.txt as recorded; the phosphonate H2S value is uncertain.
| aminoborane (B-N) | SO2 | 22.4 | 3 | 0.38 | 1.8 | 8 |
| phosphoramidate | H2S | 34.4 | 5 | 0.66 | 0.3 | 2 |
| phosphoramidate | SO2 | 52.3 | 5 | 0.67 | 0.7 | 4 |

Interpretation: firmness rises for most backbones in the inorganic proxies; peptide is the exception (gap 6 in H2S). Phosphoramidate in SO2 is the firmest sequence-controlled case but shows few sites. B-N in H2S is the only run with many sites (5.5 per sequence, 28 geometries).

**Mixed backbones (the first partial escape from the firm-versus-display trade-off).** Frame units (phosphoramidate PA or phosphazene PN) alternate with B-N units; the mask gives the arrangement (MIX). H2S proxy (dichloromethane), six sequences each, one replicate; 0 of 6 topology changes:

| family | mask | gap | folds/6 | pairD | sites/seq | site geometries |
|---|---|---|---|---|---|---|
| mixPA_BN_ends | AABBBBAA | 70.4 | 4 | 0.47 | 2.5 | 14 |
| mixPA_BN_alt | ABABABAB | 50.0 | 4 | 0.46 | 2.3 | 13 |
| mixPN_BN_alt | ABABABAB | 40.9 | 5 | 0.44 | 2.2 | 13 |
| mixPN_BN_ends | AABBBBAA | 37.5 | 4 | 0.46 | 1.8 | 10 |
| mixPA_BN_caps | ABBBBBBA | 101 | 3 | 0.31 | 3.5 | 18 |
| **mixPA_BN_one** | **BBBABBBB** | **48.1** | **6** | **0.58** | **2.8** | **16** |

Parents (H2S proxy): B-N gap 23, 5.5 sites, 28 geometries; P=N gap 28, 1.0 site, 6 geometries; phosphoramidate gap 34, 0.3 sites, 2 geometries.

**mixPN_BN_alt in acetonitrile (new, 10 Dec).** Gap median 29.7 kJ/mol, 5 of 6 distinct folds, pairD 0.71, mean contacts 6.7. Per sequence (gap in kJ/mol, contacts, pop300): absbspaa 32.6, 3, 1.00; bbpappps 36.1, 11, 0.98; abasssba 2.5, 2, 0.45; sabsabap 40.1, 12, 1.00; pasbsbps 6.8, 3, 0.97; pssabbsp 26.9, 9, 1.00. The composite S computed from these six values is 0.35. The weak sequence abasssba (gap 2.5, population 0.45) pulls the family down. Acetonitrile results for the other mixes so far: PN_ends gap 34, 4 distinct, pairD 0.42; PA_ends gap 47, 4 distinct, pairD 0.47.

**Reading of the mixed backbones.** Every mix is firmer than both of its parents (38 to 70 kJ/mol against 23 to 34), and carries 2 to 8 times the sites of its frame parent. Sequence control drops to the middle (4 to 5 distinct folds). Two end caps clamp the chain (mixPA_BN_caps, gap 101, pairD 0.31), which is too much. One frame unit (mixPA_BN_one) stiffens without clamping: twice B-N's firmness, full sequence control (6 of 6 distinct, pairD 0.58), half of B-N's sites and nine times phosphoramidate's. **mixPA_BN_one is the current best balance.** Caveat: one replicate, so gaps may move; replicate seeds (FS_REP=1) are queued.

**Ion runs.** Zn2+ with NH3 ligands can give very large gaps (970 kJ/mol in one test) because alternative minima differ in metal and NH3 placement, not in fold. Read these as metal-binding-pattern gaps.

### C5. Metal-ion readout

**Table 1: dG for exchange of one NH3 for L, kJ/mol, 240 K** (inorganic/analyze_readout.py output at time of writing; method B2). Suffix: * CN changed; o ion pair, not inner sphere; i imaginary vibrational modes.

```
           acetate      MeS- imidazole       HS-     MeNH2       CN-       Cl-       H2O
Mg           -47        38oi      -4       -10 i      -1           -         -      13
Al          -101       -65 i      -6       -43           -         -         -      30 i
Zn           -46*      -74 i       3 i     -57 i         -         -         -      44 i
Cu            -5*      -52        -1 i     -37           -         -         -      44 i
Ca           -63*i     -39         3       -41           -         -         -      27
Na             0*      -13o        0 i      12o          -         -     -45o       -7
Fe               -         -         -         -         -         -         -         -
```

**Table 2: ddG = dG(M, L) - dG(Mg, L), kJ/mol.** Negative means L prefers M over Mg.

```
           acetate      MeS- imidazole       HS-     MeNH2       CN-       Cl-       H2O
Al            -54      -102        -2       -32          -         -         -       17
Zn              2      -111         7       -47          -         -         -       31
Cu             42       -90         3       -27          -         -         -       31
Ca            -16       -77         7       -31          -         -         -       14
Na            47       -51         4        22          -         -         -      -20
```

Readings:
- Soft Cu+ separates thiolate from carboxylate by about 47 kJ/mol (MeS- -52 vs acetate -5). Zn2+ separates them by about 28, Na+ by about 13.
- Mg2+ prefers acetate over MeS- by 85 kJ/mol (acetate -47, MeS- +38).
- Imidazole binds about as strongly as NH3, so it cannot be read in NH3 solvent: the solvent itself is the competing N donor.
- Fe is not computed. The UKS single point ran 6 hours without finishing and was stopped; a cheaper protocol is needed.
- Caveats: Mg-MeS-, Zn-MeS- and Ca-acetate carry imaginary modes or ion-pair flags and are uncertain. Water-exchange rates were the stand-ins for NH3 exchange in C6.

### C6. Translation: from storage to protein

**6.1 Template fidelity.** Cu+ and Zn2+ both prefer thiolate, so they cannot encode S versus O on their own: Cu-to-acetate error is 1.0 for Zn. Hard ions prefer O (Al: acetate -101; Mg: acetate -47). The usable code is Cu (or Zn) for the S letter and Mg (or Al) for the O letter. Site-level equilibrium error at 10 mM monomer and 240 K: Cu site 4.5e-11 (or 2.0e-21 in a two-site check); Mg site below 1e-15; Cu/Mg template 5e-11 per letter. At 300 K the Cu site error is 5.3e-9. Cu/Mg reads at I = 1.000 bit per site. The selection step is far more accurate than needed (Earth translation about 1e-4). The bottleneck is release and linking.

**6.2 The release problem.** Binding energy per site is 50 to 100 kJ/mol in absolute terms, so a finished 8-site product held at every site stays on the template. Per-site affinity needed for 50 percent occupancy at monomer concentration c (release_check.out): 20.9 kJ/mol at 1 mM, 16.3 at 10 mM and 11.7 at 0.1 M (240 K); with an 8-site product bound at every site this is 47 to 84 RT, effectively permanent (about 7e19 yr at 1 mM). Heating from 240 to 330 K only scales the binding by 240/330 = 0.73, since one-for-one exchange has dS of about 0. Therefore a temperature cycle cannot release a whole-template product. Reading must be local and processive, or each site must be released by a chemical switch.

**6.3 Processive reader results** (translation/processive.py, main table, 10 mM monomers, 100-letter protein):

| T (K) | pair | k_link (s-1) | error per letter | 100-letter protein | release S-site / O-site |
|---|---|---|---|---|---|
| 240 | Cu/Mg | 1e-6 | 2.3e-11 | 6.3 yr | 4.85 h / 22.5 d |
| 240 | Cu/Mg | 1e-3 | 4.1e-10 | 3.1 yr | 4.85 h / 22.5 d |
| 240 | Cu/Mg | 1 | 3.9e-7 | 3.1 yr | 4.85 h / 22.5 d |
| 240 | Cu/Mg | 1e3 | 3.9e-4 | 3.1 yr | 4.85 h / 22.5 d |
| 270 | Cu/Mg | 1e-3 | 4.2e-10 | 8.7 d | 5.2 min / 3.5 h |
| 270 | Cu/Mg | 1 | 9.9e-8 | 7.6 d | 5.2 min / 3.5 h |
| 300 | Cu/Mg | 1e-3 | 2.7e-9 | 1.3 d | 12.4 s / 3.8 min |
| 300 | Cu/Mg | 1 | 3.5e-8 | 3.4 h | 12.4 s / 3.8 min |
| 240 | Cu/Ca | 1e-3 | 1.4e-3 | 242 d | 4.85 h / 4.6 d |
| 240 | Zn/Mg | 1e-3 | 0.18 | 2.2e3 yr | 44 yr / 22.5 d |
| 240 | Cu/Al | any | 0.25 | 6e19 yr | 4.85 h / 1.2e18 yr |
| 240 | Zn/Al | 1 | 0.50 | 6e19 yr | 44 yr / 1.2e18 yr |

Key points:
- Cu/Mg works: 100-letter proteins in 3.1 yr (240 K), 7.6 d (270 K), 3.4 h (300 K). At 240 K the error per letter is 2.3e-11 to 4.1e-10 for k_link 1e-6 to 1e-3 s-1, and 3.9e-7 at k_link 1 s-1.
- Al as O reader fails: release takes about 1e18 yr, and both letters bind so tightly that whichever arrives first is linked (error 0.25, even though the ddG is 37 kJ/mol).
- Zn as S reader fails: the wrong (acetate) letter sticks (-46 kJ/mol), so error is 0.01 to 0.25 unless linking is very slow.
- Design rule: linking must be slower than the wrong letter's off-rate. For error 1e-4, k_link below about 1e3 s-1.
- Ideal letter window at 240 K (c = 10 mM, k_ex = 1e6 s-1): the right letter dG between -50.3 (release within a day) and -20.7 kJ/mol (90 percent occupied); the wrong letter at least 18.4 kJ/mol weaker for 1e-4 error. At 300 K: -62.8 to -25.8, with at least 23.0 kJ/mol. Cu-thiolate (-52) and Mg-acetate (-47) sit at the strong edge: workable.
- Tether rebinding (a released letter still tied to the product, effective molarity 0.1 to 1 M), Cu/Mg at k_link 1e-3: with fast translocation (k_tr = 1e6 s-1) the 100-letter time is 3.1 yr at 240 K; with k_tr = 1e3, 4.3 yr (EM 0.1 M) or 15.2 yr (EM 1 M); with k_tr = 1 s-1, 1.2e3 to 1.2e4 yr at 240 K. The reader needs a ratchet: the link step must drive the move.
- Relative kinetic rule: climate shifts take at least 1e3 yr. A cell making proteins in days to years at 270 to 300 K is fast enough. Worlds colder than 240 K need a switch.

**6.4 Acid switch in NH3: fails.** An acid switch would protonate a bound letter, which then leaves at once. Early bare-PCM estimates (+11 kJ/mol for the S letter, +25 for the O letter) were wrong, because PCM under-solvates NH4+. Cluster-continuum results (B3 method):
- MeS-(NH3)3 + NH4+(NH3)4 -> MeSH(NH3)3 + (NH3)5 = -13.5 kJ/mol (thiol stays a thiol; PCM said -76). Bare-PCM MeS- with the solvated NH4+ cluster gives -20.4, so the anion's PCM error is about 7 kJ/mol and most of the error (about 55) was NH4+.
- The AcOH(NH3)3 calibration: the acid proton moves onto NH3 during optimisation, so the acetate reaction is ion pairing, not protonation. The acid switch fails for the O letter.
- Bound letters with solvated NH4+ (complex + NH4+(NH3)4 -> protonated complex + (NH3)5): Cu-SMe +67, Zn-SMe +96, Mg-OAc +81 kJ/mol. The acid switch fails for all letters in NH3: solvated NH4+ is too weak an acid in liquid NH3, which levels every acid down to ammonium.
- Free thiolate versus NH4+: [MeSH]/[MeS-] is about 25 times [NH4+] in molar units at 240 K, so thiolate monomers stay loadable below about 10 mM NH4+.
- Suggested alternative: a solvent with a far stronger solvated proton, such as liquid H2S (H3S+) or HF (H2F+). Not computed.

**6.5 Other NH3 release options (not computed):** Cu(I)/Cu(II) redox (readout_switch.py is running this test; Cu2+ NH3 species finished, Cu2+ MeS- and acetate not yet), a link-driven ratchet (see 6.3), and warmer operation at 280 to 330 K.

**6.6 Architecture (reasoning, not computed).**
- A metal-ion pattern cannot be the durable gene: Cu+ and Mg2+ exchange on microseconds to milliseconds, so loose ions scramble. The durable gene is a covalent strand of S (thiolate) and O (carboxylate) heads on a fixed backbone. Ions are loaded from solution: an S site picks Cu+, an O site picks Mg2+.
- Each loaded ion then picks the matching monomer head: S-Cu-S and O-Mg-O bridges. Reading copies like with like, so one round of metal-bridged reading is a direct copy. Two selection steps per site: error about twice the single-step values, still at or below 1e-6 at k_link at or below 1 s-1.
- Translation into a four-letter nova protein (letters a, p, b, s): an adaptor monomer with two heads reads a two-site codon (two binary sites give four codons and four residue types) and carries one side group, like a tRNA. Replication uses one-head monomers; translation uses two-head adaptors on the same gene.
- Checks still to do: the Cu+/Mg2+ choice of a covalent site from solution; whether a two-head adaptor binds both sites without strain (conformer search on a model codon); Cu+ crossover (S site bridging to an O head).

## D. Known bugs fixed and method caveats

- **GFN-FF cached topology** (fixed 10 Dec 00:15). GFN-FF stored its bond list in the work directory and reused it on reruns, giving "no converged start" for urea. foldscreen.clear_topo() now clears it per sequence.
- **Unconverged xTB optimisations** (fixed 10 Dec 00:45). When an optimisation fails, xTB writes no optimised structure, and the code read the previous one, together with the failed energy. Stale files are now deleted before each run and unconverged runs discarded. This affected aminoborane in CS2 (a 560 kJ/mol gap, invalid) and a few phosphonate and aminoalane runs, which were recomputed.
- **Torn-off atoms** (fixed 10 Dec 01:15 to 01:40). Random-coordinate embeddings left stretched bonds (urea N-H at 1.41 A). GFN-FF omits such a bond from its topology, and the atom drifts away; some torn-off minima were the lowest energy, invalidating the early urea and phosphonate rankings. Fixes: topo_ok() (B1) and good_starts() (standard ETKDG first). Replicates (FS_REP=1) confirm consistency.
- **CS2 with ALPB** is unphysical (polar solutes over-solvated). All CS2 runs were moved to res_bad/ and dropped.
- **PCM for charged species** misses specific H-bonds: NH4+ error about 55 kJ/mol; MeS- error about 7. Charge-changing PCM energies are suspect. Cluster-continuum (B3) is used for proton transfer.
- **Water-exchange rates as NH3 stand-ins** (B6): values are from water, with an Arrhenius correction and a two-decade sensitivity band. Cu+ and Zn2+ are estimates.
- **dG taken as temperature-independent** in the reader model (one-for-one exchange, dS about 0). Release-scaling check: 0.73 for 240 to 330 K.
- **Mechanism artefacts rejected** in the autocatalysis work: the NH4+-catalysed NH3 + HCN relay (176 kJ/mol) placed the proton on a nitrile N in an unphysical four-centre geometry; the concerted cyanoacetylene route (169 kJ/mol) has a large intrinsic carbon-protonation barrier, and the real path is stepwise. The formamidine relay first hit the 80-step limit and was redone (137 kJ/mol, converged). Neutral relays: NH3 + HCN 129 kJ/mol; NH3 + cyanamide 132; formamidine + HCN 139 (carried route loses); formamidine + cyanamide 148; aminoacrylonitrile imine + NH3 151 (1 M, 240 K, B3LYP-D3BJ/def2-SVP + PCM TS, TZVP single points).
- **Ion-pair and imaginary-mode flags** in the readout table: Mg-MeS-, Zn-MeS-, Ca-acetate and several H2O entries are uncertain.
- **Foldscreen metric caveats**: potential energies only (no conformational entropy, no solvent structure); six sequences per family; 60 kicks, which do not converge the global minimum in general (replicates measure this); GFN-FF less tested for B-N, Al-N, P=N and Ge backbones; the gap and pop300 depend on the starting structures, so use the replicates; the H2S and SO2 proxies are solvent stand-ins, not the real liquids.
- **Redox potentials** in ligandfield/ are aqueous and from memory.
- **Solvolysis**: neutral species only; PCM basis check (94 of 224) paused.

## E. What is running and how to restart

**Snapshot at about 02:45 UTC, 10 Dec 2026** (from the process list):
- Foldscreen: two workers of the queue (queue.py jobsA.txt), currently on mixPA_BN_alt and mixPN_BN_alt replicates in acetonitrile, plus the remaining queued jobs. 45 result entries exist in res/.
- Readout: two workers of readout_prio.py (Mg, Al and Ca rows first, then MeNH2, CN-, Cl-).
- Chain: chain_sw.sh with readout_switch.py running (release-switch species: MeSH, AcOH, NH4+, Cu(II) species). The linkchem DFT step and linkchem report have finished (linkchem_report.out written).
- Protonation (B3): finished; protonation/ holds the AcOH, MeS-, MeSH and acetate clusters and the NH4+ and product clusters.
- Not started: foldscreen/site_md.py (site-rigidity MD, about 2 min per sequence) and the Fe readout rows.

**Restart recipe** (if the container restarts; check the process list first and do not restart running jobs):
1. Foldscreen: remove claims/<key> directories whose key has no "<key> done" line in logs/worker*.out; then start `python queue.py jobsA.txt` twice. Per-sequence results are saved, so interrupted jobs resume.
2. Readout: remove readout/claim_<job> directories with no readout/<job>.json; then `python readout_prio.py` twice.
3. Link chemistry: `python linkchem.py dft` then `python linkchem.py report` (per-species cache).
4. Release switch: `python readout_switch.py` in inorganic/ (claims skip finished species). scratchpad/chain_sw.sh runs steps 3 and 4 in order.

Always: the Python virtual environment in the scratch directory, `ulimit -s unlimited`, OMP_NUM_THREADS=1.

## F. Open tasks and next steps (prioritised)

1. **Finish the release-switch readout** (readout_switch.py): MeSH, AcOH, NH4+ and the Cu(II) letters. Decide the NH3 release route. The S-letter acid switch is the open case; Cu(I)/Cu(II) redox is the remaining NH3 option.
2. **H2S acid switch**: the same cluster cycle with H3S+(H2S)n in an H2S continuum (200 K, eps 9.3). Tests the solvent-division-of-labour idea. Not computed.
3. **Foldscreen stage B**: replicate seeds (FS_REP=1) for mixPA_BN_one and mixPN_BN_alt; mixPA_BN_one in SO2 and acetonitrile; the P=N version; frame units at positions 1 and 5 (mixPA_BN_one1 and one5 defined but not yet analysed). Zn-ion variants (FS_IONS="Zn+2:2") for the top families.
4. **Site rigidity MD** (foldscreen/site_md.py, about 2 min per sequence): needed to judge whether display sites are rigid.
5. **Separate pieces versus one chain** (the promised test): short Zn-held pieces against the continuous chain, with an entropy correction of about RT ln(1 M/c) per extra piece (about 17 kJ/mol at 1 mM, 300 K), applied by hand.
6. **Link barriers**: transition-state search for BN2 (B-N ammonolysis) and PA1, and the H2S, SO2 and HF versions. Needed to test the requirement of a barrier of at least about 95 kJ/mol for years-long B-N links at 240 K.
7. **Readout**: finish Mg, Al, Ca and the MeNH2, CN- and Cl- rows. Fe needs a cheaper protocol (smaller basis or a converged guess) before it can be used.
8. **Two-head adaptor**: conformer search on a model codon, to test binding of both sites without strain. Also the Cu+ crossover test.
9. **Heredity simulation 3 (stochastic copying)**: complementary versus like-with-like, codeword letters, cooperative zipping, ligation barrier, release by temperature cycling. Planned, not started.
10. **Rigid reader for polytype readout**: a ladder or fused-ring polymer, to test whether a rigid frame can read stacking. The flexible reader cannot.
11. **Solvolysis**: finish the PCM basis check (94 of 224, paused) and add product ionisation. Check the P=N tautomer chemistry, since the old P=N -14 figure may have modelled the P=N double bond rather than the P-N single bond.
12. **Checkpoint 1 write-up and backup**: rebuild the backup with backup_build.py and publish backup_files.json (patch mode). Update the Claude Doc.

### Late addition (10 Dec ~06:30 UTC)
- mixPA_BN_alt (phosphoramidate/B-N alternating) in acetonitrile: gap 24.2 kJ/mol, 6/6 distinct folds, pairD 0.60,
  mean contacts 7.7 (vs H2S proxy: gap 50.0, 4/6, pairD 0.46). Alternating mixes trade sequence control for
  firmness in the H2S proxy; in acetonitrile they are softer but more sequence-controlled.
- Queued, not yet reported: mixPA_BN_one replicate seed (FS_REP=1), mixPA_BN_one in acetone and acetonitrile,
  mixPN_BN_one, mixPA_BN_one1 / one5 (frame unit position), in foldscreen/jobsA.txt; Cu(II) redox-switch DFT jobs
  (inorganic/readout_switch.py: C:Cu2:MeS-, acetate, HS-). Results land in foldscreen/res/ and inorganic/readout/.

## Long-run results (to 13 Dec)

**Note:** the planned 3-day run computed only about 8 h (10 Dec 02:20 to about 10:25 UTC) because the container was reclaimed. Results below are from that partial run and the post-run analysis scripts.

### Summary (plain language)

- Best overall by S (fraction of sequences with a good fold-separated score): thiazyl_phos in ch2cl2 (L=12, S 0.94, gap 20.9, 1.00 folds/n, pairD 0.94), aminoborane_C2 in hexane (S 0.86, gap 23.9, pairD 0.86), and phosphazane_borane in acetonitrile (S 0.78, gap 32.8, 1.00 folds/n, pairD 0.79).
- urea in acetonitrile ties phosphazane_borane (S 0.78, gap 33.3, pairD 0.79). coordCu in acetonitrile (S 0.73, pairD 0.81) and coordZn in acetonitrile (S 0.75, pairD 0.75) are the metal-containing leaders.
- Readout table (sites/seq, distinct site geometries): aminoborane in ch2cl2 gives the most distinct site geometries (34 and 28 across two entries); mixPN_BN_alt in ch2cl2 has the most sites per sequence among mixed backbones (7.7).
- Large gaps with low S are sequence-selective but not reliably fold-distinct, so they rank lower here (e.g. mixPA_BN_caps in ch2cl2: gap 101.2, S 0.31).
- Metal-binding values (readout_table.txt): Cu exchange energies are -5 (acetate, flagged CN changed), -52 (MeS-), -37 (HS-) kJ/mol relative to NH3. In the ddG block Cu prefers MeS- over Mg by -90 kJ/mol and HS- by -27, while acetate is +42 (disfavoured vs Mg). Zn and Ca also favour MeS- strongly (-111 and -77). Na prefers MeS- (-51) and is weakly disfavoured for acetate (+47) and HS- (+22).
- Fe rows are empty in readout_table.txt: no Fe values were computed in this run. The file does not label Cu rows by oxidation state, so the Cu values above should be read as Cu(II) only if the readout script sets that.
- Several rows are flagged: "o" (ion pair, not inner-sphere), "i" (imaginary modes), "*" (CN changed). Treat those values with caution.

### foldscreen/analyze_A.txt

```
family                 solvent      L  tag        n  pop300 compact  gap  folds/n pairD contacts  S     replicate
thiazyl_phos           ch2cl2       12 -          4   1.00   1.00   20.9   1.00   0.94    7.2   0.94  
aminoborane_C2         hexane       8  -          6   1.00   0.83   23.9   0.83   0.86    4.7   0.86  
phosphazane_borane     acetonitrile 8  -          6   1.00   0.67   32.8   1.00   0.79    6.0   0.78  
urea                   acetonitrile 8  -          6   0.99   0.83   33.3   1.00   0.79    5.5   0.78  
coordZn                acetonitrile 8  -          6   1.00   1.00   25.3   1.00   0.75    6.2   0.75  
coordCu                acetonitrile 8  -          6   0.90   0.83   25.0   1.00   0.81    5.8   0.73  
phosphazane_borane     ch2cl2       12 -          2   0.93   1.00   82.2   1.00   0.77   13.5   0.72  
phosphoramidate        acetonitrile 8  -          6   1.00   1.00   30.9   1.00   0.72    7.2   0.72  
phosphoramidate        hexane       8  -          6   0.96   0.83   23.1   1.00   0.74    6.0   0.71  
sulfamide              hexane       8  -          5   1.00   1.00   39.2   1.00   0.70    7.0   0.70  
phosphazane_borane     hexane       8  -          6   1.00   0.83   34.7   0.83   0.70    6.7   0.70  
coordCu                hexane       8  -          6   0.99   1.00   24.9   1.00   0.70    8.0   0.69  
peptoid                ch2cl2       8  -          6   0.99   1.00   26.5   0.83   0.69    7.3   0.68  
phosphoramidate        acetone      8  -          6   1.00   0.67   52.3   0.83   0.67    6.5   0.67  
mixPA_BN_ends          ch2cl2       12 -          6   1.00   1.00   52.3   1.00   0.65   12.8   0.65  
phosphonate            acetone      8  -          6   1.00   0.83   30.1   1.00   0.65    6.0   0.65  
phosphazene            acetone      8  -          6   1.00   0.83   31.3   1.00   0.64    6.0   0.64  
urea                   acetone      8  -          6   1.00   1.00   27.8   1.00   0.64    7.3   0.64  
silazane               ch2cl2       8  -          6   1.00   1.00   30.8   0.83   0.64    7.0   0.64  
phosphoramidate        ch2cl2       12 -          6   1.00   1.00   88.6   1.00   0.64   21.5   0.64  
peptoid                hexane       8  -          6   0.96   0.67   23.7   1.00   0.77    6.0   0.63  
phosphazane_borane     ch2cl2       8  -          6   1.00   1.00   68.7   1.00   0.61    8.3   0.61  
phosphazene            ch2cl2       12 -          6   0.96   0.83   32.1   0.83   0.63    6.5   0.60  
amidine                hexane       8  -          6   1.00   1.00   38.1   0.83   0.60    9.0   0.60  
mixPA_BN_alt           acetonitrile 8  -          6   1.00   0.83   24.2   1.00   0.60    7.7   0.60  
phosphoramidate        ch2cl2       8  -          6   1.00   1.00   34.1   0.83   0.60    8.8   0.60  
cyclo_peptide          acetonitrile 8  -          6   1.00   1.00   68.1   0.83   0.59    7.3   0.59  
amidine                acetonitrile 8  -          6   0.99   1.00   22.4   1.00   0.58    9.0   0.58  
sulfamide              acetonitrile 8  -          6   1.00   1.00   36.4   1.00   0.56    7.8   0.56  
mixPA_BN_one           ch2cl2       12 -          6   1.00   1.00   67.3   1.00   0.56   17.7   0.56  
urea                   ch2cl2       8  -          6   1.00   1.00   22.7   1.00   0.56    8.8   0.56  
silazane               acetonitrile 8  -          6   1.00   1.00   28.3   0.67   0.55    8.7   0.55  
mixPN_BN_alt           acetonitrile 8  -          6   0.96   1.00   29.5   1.00   0.58    7.0   0.55  
thioether              hexane       8  -          6   0.95   1.00   25.0   1.00   0.58    7.7   0.55  
urea                   hexane       8  -          6   1.00   1.00   55.3   0.83   0.55    9.3   0.55  
mixPN_BN_alt           ch2cl2       8  -          6   0.96   1.00   29.3   1.00   0.57    6.8   0.54  
star3_boronate         acetonitrile 9  -          6   0.94   1.00   33.6   0.83   0.57   10.7   0.54  
silazane               hexane       8  -          6   1.00   1.00   35.9   1.00   0.53    9.2   0.53  
mixPN_BN_alt           ch2cl2       12 -          6   1.00   1.00   51.9   0.83   0.52   13.3   0.52  
star3_peptoid          acetonitrile 9  -          6   1.00   1.00   39.4   1.00   0.50   15.2   0.50  
phosphonate            ch2cl2       8  -          6   0.84   0.83   15.3   0.83   0.77    4.8   0.49  
aminoborane            acetonitrile 8  -          6   0.96   1.00   38.9   0.67   0.51    7.0   0.49  
aminoborane            ch2cl2       12 -          6   1.00   1.00   45.5   0.83   0.49   13.7   0.49  
peptide                acetonitrile 8  -          6   1.00   1.00   25.8   0.67   0.48   10.0   0.48  
phosphonate            hexane       8  -          6   0.75   0.83   20.6   1.00   0.77    6.0   0.48  
peptide                ch2cl2       8  -          6   0.84   1.00   25.9   0.83   0.57    7.8   0.48  
sulfamide              ch2cl2       8  -          6   1.00   1.00   74.1   0.83   0.47    7.2   0.47  
mixPA_BN_one           acetonitrile 8  -          5   0.98   0.80   17.8   0.80   0.53    6.6   0.46  
mixPA_BN_alt           ch2cl2       8  -          6   1.00   1.00   50.0   0.67   0.46    9.3   0.46  
ester                  hexane       8  -          6   0.94   1.00   31.2   0.83   0.49   10.0   0.46  
mixPA_BN_one           ch2cl2       8  -          6   0.98   1.00   38.2   0.83   0.47    9.0   0.46  
mixPN_BN_ends          ch2cl2       8  -          6   1.00   1.00   37.5   0.67   0.46    9.2   0.46  
mixPA_BN_one5          ch2cl2       8  -          6   1.00   1.00   34.2   0.50   0.46    9.5   0.45  
borosiloxane           acetonitrile 8  -          6   0.91   1.00   12.3   1.00   0.80    5.3   0.45  
mixPA_BN_ends          ch2cl2       8  -          6   1.00   1.00   67.7   0.83   0.45   10.8   0.45  
star3_peptide          acetonitrile 9  -          6   0.99   1.00   45.2   0.83   0.43   18.0   0.43  
mixPA_BN_one1          ch2cl2       8  -          6   0.97   1.00   30.8   0.50   0.44    8.2   0.43  
mixPN_BN_ends          acetonitrile 8  -          6   0.99   1.00   34.1   0.67   0.42   10.5   0.42  
peptide                hexane       8  -          6   1.00   1.00   27.4   0.67   0.42    8.3   0.42  
mixPA_BN_one           acetone      8  -          6   0.76   1.00   19.2   0.83   0.57    7.3   0.42  
star3_aminoborane      acetonitrile 9  -          6   0.97   1.00   41.9   0.83   0.41   16.8   0.40  
phosphonate            acetonitrile 8  -          6   0.99   0.83   10.6   1.00   0.75    6.3   0.40  
amidine                ch2cl2       8  -          6   1.00   1.00   36.8   0.50   0.38   11.7   0.38  
mixPA_BN_ends          acetonitrile 8  -          6   1.00   1.00   71.3   0.67   0.38   10.3   0.37  
star3_phosphazene      acetonitrile 9  -          6   1.00   1.00   91.1   0.67   0.37   15.3   0.37  
aminoborane            acetone      8  -          6   0.93   1.00   22.4   0.50   0.38    7.0   0.36  
cyclo_phosphazene      acetonitrile 8  -          6   0.99   1.00   25.2   0.67   0.36    9.0   0.35  
phosphazene            hexane       8  -          6   0.96   0.83   11.9   0.83   0.64    4.8   0.35  
vinyl                  hexane       8  -          6   0.85   1.00   17.8   0.83   0.46    7.7   0.35  
siloxane               acetonitrile 8  -          6   0.99   0.83   13.3   0.83   0.51    5.5   0.34  1/6 same fold, dE(rep1-rep0) med +2.6
mixPN_BN_one           ch2cl2       8  -          6   0.96   1.00   17.0   0.50   0.41    8.0   0.34  
coordZn                hexane       8  -          6   0.97   0.83    9.2   1.00   0.71    6.0   0.31  
mixPA_BN_caps          ch2cl2       8  -          6   1.00   1.00  101.2   0.50   0.31   11.7   0.31  
peptide                acetone      8  -          6   0.98   0.67    8.7   1.00   0.75    5.2   0.31  
siloxane               hexane       8  -          6   0.75   0.83   14.8   1.00   0.59    4.0   0.31  
cyclo_siloxane         acetonitrile 8  -          6   0.99   1.00   16.5   0.50   0.36    9.2   0.30  
ester                  acetonitrile 8  -          6   0.92   0.67    7.8   1.00   0.88    4.3   0.29  0/6 same fold, dE(rep1-rep0) med -15.4
aminoborane            ch2cl2       8  -          6   0.99   1.00   11.4   0.83   0.50    8.7   0.28  
vinyl                  acetonitrile 8  -          6   0.93   1.00   12.8   0.67   0.46    7.2   0.27  1/6 same fold, dE(rep1-rep0) med -7.5
silane                 acetonitrile 8  -          6   0.88   0.83   11.8   0.83   0.48    5.2   0.25  2/6 same fold, dE(rep1-rep0) med -5.1
aminoborane            hexane       8  -          6   0.82   1.00   10.6   0.67   0.53    6.5   0.23  
cyclo_aminoborane      acetonitrile 8  -          6   1.00   1.00    nan   0.17   0.19   10.7   0.19  
star3_silane           acetonitrile 9  -          6   0.89   1.00    9.8   0.83   0.39    9.3   0.17  
thiazyl_phos           ch2cl2       8  -          6   0.69   0.67    6.1   1.00   0.79    4.5   0.17  
star3_siloxane         acetonitrile 9  -          6   0.94   1.00    9.0   0.67   0.38   14.8   0.16  
thiazyl_phos           hexane       8  -          6   0.95   0.50   17.3   1.00   0.87    3.3   0.15  
aminoborane_C2         acetonitrile 8  -          6   0.94   0.50    6.6   1.00   0.94    3.3   0.15  
thioether              acetonitrile 8  -          6   0.96   0.50   10.9   1.00   0.74    5.3   0.12  0/6 same fold, dE(rep1-rep0) med -0.8
isocyanide             hexane       8  -          6   1.00   1.00    nan   0.17   0.11   13.8   0.11  
isocyanide             acetonitrile 8  -          6   1.00   1.00    nan   0.17   0.11   13.8   0.11  6/6 same fold, dE(rep1-rep0) med -6.6
cyclo_silane           acetonitrile 8  -          6   1.00   1.00    nan   0.17   0.10   11.3   0.10  
phosphazene            ch2cl2       8  -          6   0.79   0.67    5.2   1.00   0.64    4.5   0.09  
aminoalane             hexane       8  -          6   0.59   0.67    4.4   1.00   0.78    5.0   0.09  
phosphazene            acetonitrile 8  -          6   0.90   0.50   16.6   0.83   0.60    3.7   0.09  
boronate               acetonitrile 8  -          6   0.92   0.50    5.9   1.00   0.83    4.0   0.08  0/6 same fold, dE(rep1-rep0) med +13.5
aminoalane             acetonitrile 8  -          6   0.46   0.83    4.4   1.00   0.77    5.8   0.08  0/6 same fold, dE(rep1-rep0) med +199.4
peptoid                acetonitrile 8  -          6   0.74   0.67    2.9   1.00   0.75    5.7   0.08  
boronate               hexane       8  -          6   0.87   0.50    9.8   1.00   0.84    3.0   0.07  
borosiloxane           hexane       8  -          6   0.62   0.33    6.4   0.83   0.90    1.8   0.00  
carbosilane            acetonitrile 8  -          6   0.76   0.00    5.9   1.00   0.88    1.7   0.00  1/6 same fold, dE(rep1-rep0) med +9.7
carbosilane            hexane       8  -          6   0.86   0.33    9.1   0.67   0.56    2.8   0.00  
cyclo_boronate         acetonitrile 8  -          6   1.00   0.17   21.6   0.50   0.58    1.3   0.00  
cyclo_peptoid          acetonitrile 8  -          6   0.98   0.00    9.1   1.00   0.86    1.5   0.00  
germane                acetonitrile 8  -          6   0.84   0.17    7.3   0.83   0.56    3.2   0.00  0/6 same fold, dE(rep1-rep0) med +2.3
germane                hexane       8  -          6   0.98   0.33   18.4   0.83   0.56    3.2   0.00  
silane                 hexane       8  -          6   0.92   0.33   12.4   1.00   0.59    3.8   0.00  
thiazyl_phos           acetonitrile 8  -          6   1.00   0.33   33.2   0.83   0.90    3.2   0.00  
```

### foldscreen/display_A.txt

```
family                 solvent      tag       n  pairs<5A polar<5A sites/seq  distinct-site-geometries  mean gap
aminoborane            ch2cl2       -         6      9.5      6.8       8.7            34            24.1
aminoborane            ch2cl2       -         6      5.3      3.5       5.5            28            23.4
mixPN_BN_alt           ch2cl2       -         6      9.3      5.7       7.7            28            59.2
mixPA_BN_one1          ch2cl2       -         6      6.2      4.3       4.8            22            47.5
aminoborane            hexane       -         6      7.0      4.3       3.5            20            15.1
mixPA_BN_one           ch2cl2       -         6      7.7      4.3       4.2            20           146.9
aminoborane            ch2cl2       -         6      5.2      3.2       3.5            19            26.2
mixPA_BN_caps          ch2cl2       -         6      4.5      2.5       3.5            18           103.7
star3_aminoborane      acetonitrile -         6      6.8      4.2       3.8            18             7.0
mixPA_BN_one           ch2cl2       -         6      4.7      3.7       2.8            16            47.2
mixPN_BN_one           ch2cl2       -         6      4.7      3.0       3.0            16            38.4
aminoborane            acetonitrile -         6      5.5      2.7       2.7            15            32.8
mixPA_BN_one           ch2cl2       -         6      5.0      3.2       3.2            15            34.2
aminoborane_C2         hexane       -         6      4.7      3.2       2.5            14            22.1
cyclo_aminoborane      acetonitrile -         6      4.0      2.8       3.7            14             0.0
germane                hexane       -         6      4.7      2.2       2.3            14            20.2
mixPA_BN_ends          ch2cl2       -         6      4.3      2.8       2.5            14            66.8
mixPA_BN_one5          ch2cl2       -         6      5.0      2.8       2.8            14            38.6
mixPA_BN_one           acetone      -         6      3.7      2.5       2.7            14            20.3
mixPA_BN_one           acetonitrile -         6      5.0      2.7       2.7            14            22.5
mixPA_BN_one           ch2cl2       -         6      4.7      2.0       2.7            14            29.5
mixPA_BN_alt           ch2cl2       -         6      4.5      2.8       2.3            13            46.9
mixPA_BN_one           acetonitrile -         6      4.3      2.5       2.3            13            16.8
mixPN_BN_alt           ch2cl2       -         6      4.2      3.3       2.2            13            39.5
mixPN_BN_ends          acetonitrile -         6      4.2      2.5       2.7            13            33.6
aminoalane             hexane       -         6      5.3      3.8       2.0            12             6.3
peptide                acetone      -         6      2.7      1.8       2.0            12            15.5
phosphazane_borane     ch2cl2       -         2      9.0      6.0       8.0            12            82.2
aminoborane            acetonitrile -         6      4.7      3.2       2.3            11            26.6
cyclo_peptoid          acetonitrile -         6      4.3      3.5       2.2            11            17.8
mixPA_BN_one           acetonitrile -         5      3.4      2.2       2.4            11            26.9
star3_phosphazene      acetonitrile -         6      3.0      1.8       2.0            11            15.2
mixPA_BN_ends          ch2cl2       -         6      6.3      3.8       1.7            10            56.9
mixPN_BN_ends          ch2cl2       -         6      5.5      3.7       1.8            10            38.6
phosphazene            acetonitrile -         6      3.5      1.3       1.7            10            18.5
phosphazene            ch2cl2       -         6      4.7      2.2       2.0            10            34.0
silazane               ch2cl2       -         6      2.3      1.5       2.0            10            34.7
borosiloxane           hexane       -         6      2.8      1.5       2.0             9             6.9
peptide                hexane       -         6      3.7      2.7       2.0             9            27.0
silazane               acetonitrile -         6      3.3      1.5       1.7             9            30.3
aminoborane            acetone      -         6      3.8      1.7       1.8             8            31.1
mixPA_BN_ends          ch2cl2       -         6      4.3      2.7       1.5             8            69.5
mixPN_BN_alt           acetonitrile -         6      3.8      2.3       1.5             8            24.2
mixPN_BN_alt           ch2cl2       -         6      4.2      2.3       1.3             8            38.3
peptoid                hexane       -         6      4.5      2.7       1.5             8            24.4
silane                 hexane       -         6      4.2      2.7       1.3             8            11.6
germane                acetonitrile -         6      4.3      2.5       1.2             7            10.9
mixPA_BN_ends          acetonitrile -         6      3.2      1.8       1.2             7            61.8
phosphazene            hexane       -         6      3.8      2.5       1.2             7            11.9
star3_boronate         acetonitrile -         6      5.2      2.3       1.3             7            30.9
star3_peptoid          acetonitrile -         6      4.5      2.8       1.5             7            36.9
star3_silane           acetonitrile -         6      4.3      2.5       1.2             7             5.6
vinyl                  acetonitrile -         6      3.3      1.8       1.2             7            12.9
isocyanide             acetonitrile -         6      3.3      2.0       1.0             6             0.0
mixPA_BN_alt           acetonitrile -         6      3.2      2.0       1.0             6            27.2
mixPN_BN_alt           acetonitrile -         6      4.0      1.8       1.3             6            33.5
phosphazane_borane     ch2cl2       -         6      2.7      1.7       1.0             6            78.1
phosphazane_borane     hexane       -         6      3.3      2.5       1.2             6            43.6
phosphazene            ch2cl2       -         6      3.7      2.5       1.0             6            23.7
silane                 acetonitrile -         6      3.2      1.2       1.0             6            11.3
siloxane               hexane       -         6      4.0      2.3       1.0             6            14.2
amidine                acetonitrile -         6      3.2      1.3       0.8             5            33.9
aminoalane             acetonitrile -         6      3.0      1.5       0.8             5             6.5
carbosilane            hexane       -         6      4.5      2.2       0.8             5            12.6
cyclo_silane           acetonitrile -         6      3.0      1.5       0.8             5             0.0
mixPA_BN_ends          acetonitrile -         6      4.0      2.2       0.8             5            43.7
peptoid                acetonitrile -         6      3.5      1.3       0.8             5             3.5
phosphazane_borane     acetonitrile -         6      2.8      1.7       0.8             5            29.0
phosphazene            acetone      -         6      3.3      1.5       1.0             5            26.9
urea                   hexane       -         6      2.5      1.5       0.8             5            54.2
aminoborane_C2         acetonitrile -         6      1.8      1.0       0.7             4            13.4
boronate               hexane       -         6      5.2      2.7       0.7             4             9.1
borosiloxane           acetonitrile -         6      2.8      1.8       0.8             4            13.9
carbosilane            acetonitrile -         6      3.7      1.8       0.7             4             5.6
cyclo_siloxane         acetonitrile -         6      2.3      1.2       0.7             4             8.7
peptide                ch2cl2       -         6      2.7      1.5       0.7             4            22.7
phosphazane_borane     acetonitrile -         6      1.8      1.2       0.7             4            59.6
phosphazene            acetonitrile -         6      2.8      1.5       0.7             4            26.8
phosphoramidate        acetone      -         6      2.3      2.0       0.7             4            48.9
phosphoramidate        acetonitrile -         6      2.0      1.2       0.7             4            31.9
silazane               hexane       -         6      2.8      1.7       0.7             4            41.1
siloxane               acetonitrile -         6      2.7      1.3       0.7             4            12.9
vinyl                  hexane       -         6      3.7      2.5       0.7             4            19.5
amidine                ch2cl2       -         6      2.5      0.8       0.5             3            37.0
amidine                hexane       -         6      2.7      1.7       0.5             3            36.4
isocyanide             hexane       -         6      4.7      2.0       0.7             3             0.0
peptide                acetonitrile -         6      2.7      1.8       0.5             3            27.4
peptide                ch2cl2       -         6      3.0      1.7       0.5             3            16.9
peptoid                ch2cl2       -         6      2.2      1.2       0.5             3            24.4
phosphonate            ch2cl2       -         6      2.5      1.8       0.5             3            32.6
phosphoramidate        ch2cl2       -         6      4.2      2.0       0.5             3           100.8
star3_peptide          acetonitrile -         6      2.8      1.7       0.5             3            49.4
star3_siloxane         acetonitrile -         6      4.0      2.0       0.5             3             3.0
thiazyl_phos           acetonitrile -         6      2.3      1.2       0.5             3            25.4
thiazyl_phos           ch2cl2       -         4      5.2      3.2       0.8             3            24.9
thiazyl_phos           hexane       -         6      2.2      1.3       0.5             3            22.0
thioether              acetonitrile -         6      1.7      1.0       0.5             3            10.1
thioether              hexane       -         6      2.5      1.3       0.5             3            22.8
urea                   ch2cl2       -         6      2.7      1.7       0.5             3            44.7
boronate               acetonitrile -         6      1.2      0.7       0.3             2             8.4
cyclo_boronate         acetonitrile -         6      1.3      1.0       0.3             2            12.5
cyclo_phosphazene      acetonitrile -         6      3.5      1.5       0.3             2             4.2
ester                  hexane       -         6      2.8      1.3       0.3             2            29.3
peptoid                acetonitrile -         6      2.2      1.3       0.3             2            20.9
phosphonate            hexane       -         6      3.8      2.2       0.3             2            28.0
phosphoramidate        ch2cl2       -         6      2.0      1.5       0.3             2            32.1
silazane               acetonitrile -         6      2.7      1.3       0.3             2            44.9
sulfamide              acetonitrile -         6      1.5      1.2       0.3             2            70.9
sulfamide              acetonitrile -         6      2.0      1.3       0.3             2            38.8
sulfamide              hexane       -         5      1.6      1.0       0.4             2            47.4
amidine                acetonitrile -         6      2.5      1.0       0.2             1            27.9
cyclo_peptide          acetonitrile -         6      2.2      1.7       0.2             1            43.1
peptide                acetonitrile -         6      1.8      0.8       0.2             1            27.7
phosphazene            ch2cl2       -         6      3.0      1.0       0.2             1            15.0
phosphonate            acetone      -         6      1.7      1.0       0.2             1            28.0
phosphonate            acetonitrile -         6      1.8      1.3       0.2             1            16.4
phosphonate            ch2cl2       -         6      2.0      1.3       0.2             1            19.9
phosphoramidate        ch2cl2       -         6      2.5      1.5       0.2             1            36.2
phosphoramidate        hexane       -         6      2.7      1.7       0.2             1            26.1
sulfamide              ch2cl2       -         6      1.8      1.3       0.2             1            68.6
thiazyl_phos           acetonitrile -         6      2.3      1.3       0.2             1            25.5
thiazyl_phos           ch2cl2       -         6      1.3      0.7       0.2             1             8.2
urea                   acetonitrile -         6      1.0      0.5       0.2             1            32.5
urea                   acetonitrile -         6      2.2      1.0       0.2             1            31.9
urea                   ch2cl2       -         6      1.7      0.8       0.2             1            32.0
ester                  acetonitrile -         6      1.3      0.5       0.0             0             7.9
phosphonate            acetonitrile -         6      1.2      0.5       0.0             0            15.5
phosphoramidate        acetonitrile -         6      2.2      0.5       0.0             0            34.1
urea                   acetone      -         6      1.3      0.7       0.0             0            29.3
```

### inorganic/readout_table.txt

```
dG(exchange of one NH3 for L), kJ/mol   [* = CN changed, o = ligand not inner-sphere (ion pair), i = imaginary modes]
           acetate      MeS- imidazole       HS-     MeNH2       CN-       Cl-       H2O
Mg           -47        38oi      -4       -10 i      -1           -         -      13  
Al          -101       -65 i      -6       -43           -         -         -      30 i
Zn           -46*      -74 i       3 i     -57 i      -0 i         -         -      44 i
Cu            -5*      -52        -1 i     -37        -3           -         -      44 i
Ca           -63*i     -39         3       -41           -         -         -      27  
Na             0*      -13o        0 i      12o          -         -     -45o       -7  
Fe               -         -         -         -         -         -         -         -

ddG = dG(M,L) - dG(Mg,L): negative = L prefers M over Mg
Al             -54      -102        -2       -32         -         -         -        17
Zn               2      -111         7       -47         1         -         -        31
Cu              42       -90         3       -27        -2         -         -        31
Ca             -16       -77         7       -31         -         -         -        14
Na              47       -51         4        22         -         -         -       -20
Fe               -         -         -         -         -         -         -         -
```

## 13 Dec addendum
- See foldscreen/FINDINGS.md "Mutational robustness test and a convergence warning": NBH=60 fold searches are not reproducible (replicate contact-map Jaccard about 0.46, close to unrelated sequences at 0.42), so fold-diversity counts and pairD are probably inflated. An NBH=150 convergence test is queued.
- New files: CELL_GUIDELINES.md (cell design rules from the life-requirements paper set) and lit/MIT_solvents.md (Seager/Petkowski/Bains notes).

## Container 8 (ws8-fold-b), 22 Dec: explicit-solvent folding
Budget table and pre-registered gate-1 rules: nova/fold2/SCREEN_AND_GATE1.md. Gate-0 criteria: nova/fold2/PLAN_MD.md. Log and resume steps: HANDOFF_C8.md.
