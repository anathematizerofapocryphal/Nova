> **Superseded (2026-12-09):** this file predates the corrected relative kinetic rule and the adversarial review (../review/assumption_review.md). Its "ruled out (firm)" verdicts for melts, metals and supercritical fluids are reopened; see the checkpoint doc for current verdicts.

# Inorganic and little-studied solvents: can any of them carry a code that is translated into a folding polymer?

Tags: [C] computed in this project (scripts in /home/user/nova), [S~] literature value quoted from memory, not re-checked against the source, [E] order-of-magnitude estimate, [A] assumption.

The test is the same for every solvent. A working system needs all four of these:

1. **Information lifetime.** The stored sequence has to outlast many copying rounds. Taking "copy at least once a day, keep the backbone for 10 years" as the bar, the fastest scrambling path needs a barrier at or above the "bb>=" column in physics.py. That's about 97 kJ/mol at 240 K, 164 at 400 K, 311 at 750 K and 589 at 1400 K [C].
2. **Copying chemistry that runs.** At least one bond-making step has to run within a day. That needs a barrier at or below about 31 kJ/mol at 94 K, 81 at 240 K, 137 at 400 K and 260 at 750 K [C].
3. **A readable code.** Letters have to be told apart by some interaction (H-bond, charge, dative, metal–ligand, shape, stacking) that beats the solvent's own competition for the same sites.
4. **A folding force,** so the translated polymer has a defined shape: a solvophobic effect, internal H-bonds or ion pairs, or metal crosslinks.

## Molten fluorides (FLiBe-type, 640–1000 K)

- **Lifetime.** The melt's own structure relaxes in about 1e-12 s (Maxwell time η/G∞, η ≈ 0.01 Pa·s [S~]). Any code written in the melt itself is lost at once.
- **Covalent solutes.** A covalent solute polymer would need about 311 kJ/mol against every exchange path. F⁻ at about 30 M attacks Si, B, P and Al centres with low barriers, which converts them to fluoro-complexes. Only C–C and C–F backbones (perfluorocarbons) stay in range [E].
- **Recognition.** Charge codes fail, because the Debye length at 30 M ions is about 0.1 Å [C]. Metal–ligand and dative codes fail, because F⁻ at tens of molar outcompetes any ligand on a polymer for every Lewis-acidic site. That's a fluoride analogue of the handoff doc's P2 [E]. There's no hydrogen, so there are no H-bond codes. Shape or dispersion differences between perfluorinated groups are a few kJ/mol, below the 43 kJ/mol needed for a 1e-3 error at 750 K [E].
- **What survives.** Crystal codes. Chiral BeF₂ (the handoff's 1-bit replicator) and layered fluoride crystals copy a few bits by nucleation, but they can't be translated into a folding polymer.
- **Verdict.** Ruled out for translation (firm). Kept as a source of mineral templates.

## Chloride and chloroaluminate melts (AlCl₃–NaCl, about 380–600 K)

- **Lifetime.** Organic C–C, C–N and aromatic frameworks survive basic and neutral chloroaluminate melts. They're used industrially as solvents [S~]. Acidic melts (excess AlCl₃) do Friedel–Crafts chemistry and attack aromatics.
- **Recognition.** In basic melts, free Cl⁻ (several molar) is a very strong H-bond acceptor. Chloride ionic liquids dissolve cellulose because Cl⁻ breaks its H-bonds [S~]. That kills H-bond codes in the same way.
- **The neutral-melt loophole.** A 1:1 melt holds almost no free Cl⁻ (2 AlCl₄⁻ ⇌ Al₂Cl₇⁻ + Cl⁻, K ≈ 1e-7 [S~]), and AlCl₄⁻ is a weakly coordinating anion. The remaining competitor is the cation. Na⁺ at about 10 M binds carbonyl and P=O acceptors strongly. An organic cation (alkylpyridinium, imidazolium) would not, but there's no known abiotic source for such cations in bulk.
- **Verdict.** Not ruled out. A neutral chloroaluminate or organic-cation ionic liquid could in principle carry H-bond codes at about 400–450 K. This is a long shot because of the cation and the planetary source. It's worth one DFT check of Na⁺ binding to the code groups before it's dropped.

## Carbonate melts (natrocarbonatite, about 770–900 K) and silicate melts (above 1300 K)

- **Lifetime.** Viscous silicate melts reach η ≈ 1e5–1e8 Pa·s, so their structure relaxes in microseconds to milliseconds [E]. Storing information for days would need η ≈ 1e15, which is a glass, not a liquid.
- **Covalent solutes.** C–C cracking at 800 K has a half-life of minutes (Ea about 280 kJ/mol, A about 1e15 s⁻¹ [E]). That's below the 333 kJ/mol bar.
- **Verdict.** Ruled out for molecular codes (firm). Crystals that grow from these melts, such as polytypes and layered silicates, can copy stacking sequences. These are template surfaces for another phase, not nova proteins.

## Liquid sulfur (388–718 K)

- **Lifetime.** Above 432 K, S₈ rings open into radical chains, and S–S metathesis would scramble any heteroatom sequence in a polysulfide. Between 388 and 432 K the liquid is mostly S₈ rings. It acts as a hot, polarizable apolar solvent (ε about 3.5 [S~]; MEP gives α 1.5, β 0.4 [C]). Amides, aromatics and C–C frameworks should last hours to days at about 400 K. Amines open S₈ rings at room temperature, so basic N groups are excluded [S~].
- **Recognition.** H-bond codes look viable. S₈ is a poor acceptor, so donors stay free; see hbond.py. Charge codes fail because ions pair up (Bjerrum length 24× the ion radius [C]).
- **Folding.** There's no solvophobic drive for apolar groups (Gordon parameter about 1.2 [C]). Polar groups cluster instead, giving inside-out folding.
- **Feedstock.** Io-type worlds have very little C, H or N. A sulfur liquid on a carbon-rich world would be needed.
- **Verdict.** Not ruled out on chemistry. The narrow 388–432 K window and the missing feedstock make it a long shot.

## Liquid SO₂ (198–263 K)

- **Recognition.** SO₂ is aprotic, with ε about 15 [S~], inside the 10–25 window for charge codes (charge-letter error about 2e-8 at 250 K [C]).
- **Problem.** SO₂ is a Lewis acid. It binds amines (R₃N·SO₂, about 40–50 kJ/mol [S~]) and halide or carboxylate anions. Cationic letters would have to be quaternary ammonium or phosphonium, and anionic letters weakly basic sulfonates.
- **Feedstock.** Io again lacks C, H and N.
- **Verdict.** Chemically promising for charge codes, poor for abiotic supply. Kept as a second-tier charge-code solvent.

## Liquid CO₂ (217–304 K, above 5.2 bar) and cool supercritical CO₂ (above 304 K, 74 bar)

- **Character.** Apolar and quadrupolar, with ε about 1.5 [S~]; MEP gives α 1.8, β 1.1 [C]. That's similar to chloroform as an H-bond competitor.
- **Problem.** Primary and secondary amines form carbamic acids or carbamates reversibly, so code groups must avoid free N–H amines [S~]. Amides, ureas, imides and phosphine oxides are fine.
- **Folding.** There's no solvophobic drive (Gordon about 0.3 [C]). Folding would rely on internal H-bonds, as in toluene.
- **Planets.** Thick-CO₂ super-Earths near the outer habitable zone, or subsurface CO₂ under pressure. CO₂ is abundant, which is an advantage over toluene-type oils: it doesn't need a carbon-rich star.
- **Verdict.** A serious, little-studied apolar candidate. It joins the apolar shortlist.

## Liquid H₂S (188–213 K)

- **Character.** A weak H-bond solvent (MEP α 1.5, β 2.5 [C]), cold enough to amplify discrimination. Ions pair heavily (Bjerrum length 18× [C]).
- **Problem.** A 25 K liquid range at 1 bar, and no planetary setting where H₂S is the bulk liquid.
- **Verdict.** Chemistry works for H-bond codes. Ruled out on planetary abundance, not chemistry, so it could return as a component of a mixed solvent.

## Liquid N₂, CH₄, C₂H₆ (Titan, 63–185 K)

- **Kinetics.** Thermal copy chemistry must have barriers ≤ 31 kJ/mol at 94 K [C]. Ordinary condensation reactions (60–100 kJ/mol) are excluded.
- **Workarounds.** Steps with no thermal barrier: H-bond or dative association, radical recombination, and photochemistry.
- **Lead: topochemical photopolymerization.** Diacetylenes polymerize in ordered stacks under UV at cryogenic temperatures [S~], and diacetylene (C₄H₂) is present on Titan [S~]. A template could line up monomers by H-bonding, and sunlight or particle radiation could fix them, so the energy comes from photons, not heat. This isn't proven impossible.
- **Problem.** Polar solutes are almost insoluble in methane and ethane.
- **Verdict.** A long shot, not excluded. It's the only route I can see for the coldest liquids.

## Liquid H₂ (14–33 K)

Nothing polar or polarizable dissolves, and thermal barriers must be ≤ 6 kJ/mol [C]. Only photochemistry inside solids could work, and then the liquid plays no role. Ruled out (firm).

## Liquid metals (Ga, Na/K, Fe)

Conduction electrons screen charges within about 1 Å, so no electrostatic code survives. Alkali metals reduce every organic functional group. Molten iron dissolves C, N, O and H as atoms. Gallium doesn't dissolve molecular species. Ruled out (firm).

## Supercritical H₂/H₂O envelopes (sub-Neptunes, 600–3000 K)

The backbone barrier needed is ≥ 270–1000 kJ/mol, and hot water or hydrogen hydrolyses or hydrocracks organics within minutes [E]. Ruled out (firm).

## HF and concentrated H₂SO₄

- **Recognition.** Proofs P1 and P2 from the handoff hold: no neutral H-bond or basic-ligand codes. The MEP values here (HF α 5.3, H₂SO₄ α 5.3, both above every organic donor [C]) confirm the premise of P1. Charge codes fail at ε ≈ 84–100 (error 0.05–0.13 [C]).
- **What's left.** A strong solvophobic drive in H₂SO₄ (Gordon about 1.5 [C]) leaves shape and stacking codes. Those are water-like, with errors of a few percent [E].
- **Verdict.** HF is ruled out on abundance, since F is about 1e-4 of O. H₂SO₄ stays as a weak candidate, for Venus-type clouds: low-fidelity codes, but enough for short, error-tolerant catalysts.
