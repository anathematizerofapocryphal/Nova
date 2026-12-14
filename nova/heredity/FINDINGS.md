# Simulation 1 findings: whole-face stacking heredity (no pairing), 2026-12-09

Model: rings of n blocks; fibre end selects next ring near equilibrium (reversible unless binding exceeds the cap
K = k_on * t_add = 1e11 M^-1, i.e. -25 RT); pool shared by all N ring types at 0.1 M total; heritable = cycle of the
best-successor map with error < 1e-2 per addition and net growth.
(First version assumed diffusion-limited burial of every landed ring; that made all binding look irreversible.
Corrected to near-equilibrium growth; conclusions below are from the corrected model.)

1. Real contact chemistry (xTB: TCNE, pyridine, thiadiazole, triazine, benzene; with/without steric bump/hole
   channel): ZERO heritable types at 94-300 K for every scaling. Cause: a large 'stickiness' component (TCNE-like
   blocks bind everything) makes acceptor-rich rings the best successor of nearly every ring. Best error ~1e-2.
2. Ideal synthetic matrices (like-likes-like or complementary, no stickiness): heritable types exist only for faces
   of n <= 3-4 sites, and at most ~16 types (k=4, n=3). Stickiness sigma >= 5 kJ/mol (200 K) destroys them.
3. Temperature only rescales the window: the working per-site discrimination is D ~ 7-8 RT at 94, 200 and 300 K
   (D = 6, 12, 16 kJ/mol). Cold worlds are not penalised in RT units.
4. Read-length limit: total face binding must stay under the reversibility cap (~25-32 RT) while one-site mismatches
   must cost ~RT ln(n(k-1)/eps) ~ 7-9 RT -> a single read can check only ~3 sites (~3-4 bits per read at most).
5. Vertical (successor) templating fixes the next unit from the current one, so only the cycles of one fixed map
   can be inherited: LIMITED heredity whatever the letters. Unlimited heredity needs a positional mapping
   (template site i specifies copy site i, read a few sites at a time). That mapping need not be complementary:
   like-with-like self-copying works equally well in the ideal model.
6. Complex letters help by acting as error-correcting codewords (alphabet members that differ at >= d sites):
   the gap becomes d*D at the same total binding, but the cap limits a read to ~3-4 bits.

Next (Simulation 2): stochastic copying on a template with positional mapping: complementary vs like-with-like
recognition, codeword letters, cooperative zipping, ligation barrier, template release by temperature cycling.

# Inorganic Simulation I2: 2D cation-pattern copying layer to layer (pattern_copy.py), 2026-12-09
Model: arbitrary random +/- cation pattern in layer 0; each new layer equilibrates with the melt (60 Metropolis sweeps)
on top of the frozen layer below; vertical coupling Jv (Pauling/bond-valence complementarity), in-plane antiferro Jh
(cation avoidance); square (unfrustrated) vs triangular (frustrated, close-packed) layers. Units RT_growth.
- Jh = 0: Jv >= 3-4 RT copies ~1 bit/site faithfully for 20 generations (fidelity 0.997-1.000 per layer).
- Unfrustrated in-plane avoidance destroys the information: square, Jh = 4 -> <= 0.02 bits/site after 20 layers even
  at Jv = 6 RT (the layer orders itself, ignoring the template).
- Frustrated close-packed layers rescue it: triangular, Jh = 4 -> 0.29 bits/site retained after 20 generations at
  Jv = 6 (plateau, almost no decay from g = 5 to 20). Capacity bounded by the residual (Wannier) entropy
  0.323 k = 0.47 bits/site: the template chooses among degenerate ground states at no in-plane cost.
- Implication: inorganic pattern genes need geometrically frustrated cation sublattices (triangular, kagome,
  pyrochlore) - which close-packed oxide, sulfide and halide layers naturally are.
- Storage vs copying (relative rule): bulk cation hops must be slower than a generation while the surface layer
  exchanges with the melt. Hop time > 1 yr needs Ea_bulk > ~47 RT: oxides (Ea 250-400 kJ/mol) T < ~650-1000 K;
  sulfides (~150-250) T < ~400-650 K; halides (~100-150) T < ~250-380 K. These match LOW-MELTING inorganic solvents
  (chloroaluminate 360-450 K, nitrate 390 K, thiocyanate ~420-450 K, polysulfide 450-550 K, hydroxide 443 K).
Running: robustness (3 seeds, 300 sweeps, L=64): pattern_check.py.
Robustness (pattern_check.py: 3 seeds, L=64, 60 vs 300 sweeps): the frustrated plateau is real and improves with
longer equilibration (triangular Jh=4, Jv=6: 0.34 bits/site after 20 generations with 300 sweeps; square: 0.07).

## How strong are real couplings? (order-disorder criterion)
Mean field: the template field on a site from the 3 cations below is ~ half the total ordering coupling, i.e.
~ k*T_c/2 for a vertically ordering structure. Faithful copying needs >= 3.5 RT_growth, so T_growth <~ T_c/7.
Known cation/vacancy ordering temperatures [M, approximate]: chalcopyrite Cu/Fe ~830 K -> T_g < ~120 K;
pyrrhotite vacancy order ~590 K -> < ~85 K; albite Al/Si ~1000 K -> < ~140 K; dolomite Ca/Mg layers ~1400 K -> < ~200 K.
=> Equilibrium copying fails for known minerals at their usual growth temperatures. It needs (a) crystals grown far
below their ordering temperature - i.e. from LOW-temperature solvents (liquid NH3 or SO2 dissolve salts; chloro-
aluminate melts), or (b) surface/kink attachment selectivity stronger than bulk ordering (fewer neighbours, less
screening) - to be computed, or (c) kinetic (non-equilibrium) selection at attachment.

## Simulation 2: positional copying with complex (codeword) letters (copy_model.py; finished 9 Dec ~15:20 UTC)
Setup: letters are codewords of m binding sites (min Hamming distance d), chemistry-agnostic, energies in RT.
D = per-site discrimination, sigma = per-letter stickiness noise, selection near equilibrium with the reversibility
cap (K_cap 1e11), correct-monomer occupancy >= 0.5, release by a temperature swing dT/T. Information =
error-threshold length x log2(k).

| D per site | Best code (k, m, d) | eps per letter | Max information (bits) |
|---|---|---|---|
| 0.5 RT (~1 kJ/mol at 240 K) | 2, 8, 8 | 1.8e-2 | ~125 |
| 1 RT | 2, 8, 8 | 3.4e-4 | ~6,700 |
| 2 RT | 2, 8, 8 | 1.1e-7 | ~2e7 (cap-limited) |
| 4-8 RT, dT/T >= 0.5 | 2, 3-6, 3-6 | 3.9e-11 | ~6e10 (cap-limited) |

1. **Like-with-like ('self') copying performs exactly as well as complementary pairing** in every cell.
   Complementarity is not needed; a positional mapping is.
2. **Stickiness up to sigma = 1 RT barely matters** (6,866 -> 6,644 bits at D = 1). Redundant multi-site letters
   absorb promiscuous chemistry. This answers the 'universal binder' failure of Simulation 1.
3. **The best letters are binary and complex**: 8 sites per bit at weak discrimination, falling to 2-3 sites per bit
   when sites are strong. A letter is a small 'codeword' surface, not a single contact. This matches the user's point
   that letters can be complex.
4. **A per-site discrimination of only ~1 RT is enough for thousands of bits.** At 240 K that is ~2 kJ/mol per site,
   or ~0.8 kJ/mol at Titan's 94 K. Very weak contacts (dispersion, shape, sigma-hole, CT) qualify.
5. **The hard constraint is release, not recognition.** With a temperature swing of 5% or less nothing works beyond
   ~13 bits. A swing of 10% or more (e.g. 24 K at 240 K; a day-night or seasonal cycle) is needed to separate copy
   from template. Copying therefore needs an environmental cycle, or a chemical way of releasing strands.
6. Caveat: these are error-threshold ceilings for an idealised positional template. The real question becomes
   whether a chemistry can hold sites in register (a backbone or a lattice). Inorganic lattices do that for free,
   which is why the polytype and cation-pattern genes copy well.
