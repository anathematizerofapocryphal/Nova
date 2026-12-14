# Rethink (user challenge): is polarity needed? why H-bonds?

## Temperature-scaled windows (RT ln(kT/h t)); scale-free in units of RT
| T K | copy step <=1 day | <=1 yr | discrimination (err 1e-3) | storage gap 13.8RT | example |
|---|---|---|---|---|---|
| 77 | 25 | 29 | 4.4 | 8.8 | liquid N2 |
| 94 | 31 | 36 | 5.4 | 10.8 | Titan |
| 150 | 50 | 57 | 8.6 | 17.2 | warm propane |
| 200 | 67 | 77 | 11.5 | 22.9 | H2S |
| 240 | 81 | 93 | 13.8 | 27.5 | NH3 |
| 300 | 102 | 117 | 17.2 | 34.4 | MeCN/formamide |
| 400 | 137 | 156 | 22.9 | 45.9 | liquid S / urea melt |
| 700 | 243 | 277 | 40.2 | 80.3 | polysulfide/chloride melts |
| 1000 | 349 | 399 | 57.4 | 114.7 | fluoride/carbonate melts |
| 1500 | 529 | 603 | 86.0 | 172.1 | silicate magma |
Copy window ~40-46 RT, discrimination ~7 RT, storage gap ~14 RT at every T. No T is excluded by
information arguments; T selects which chemistry is "native" (barriers in the window).
Cold end bottleneck: copy/catalysis with barriers <= ~35 kJ/mol (radical, photochemical, tunnelling).
Hot end: organics fail; information must sit in solids / strong bonds; surface copies, bulk stores
(the relative rule is met for free by the surface/bulk barrier gap).

## Polarity
Not required. Apolar media had the strongest codes in our own H-bond screen (contacts -28 to -41 kJ/mol vs
-11 in NH3). Existence proofs: membrane proteins fold/function in eps~2 lipid core; enzymes stay folded and
active in dry hexane (Klibanov); foldamers fold in CHCl3; Hunter's group copies oligomer sequence by
covalent templating in organic solvent (Chem Sci 2019; Acc Chem Res 2021).
Real apolar problems: monomer solubility (need lipophilic monomers or interfaces), stickiness/kinetic
traps, no ion gradients (chemical fuel or light instead), compartments (azotosomes fail to self-assemble:
Sandstrom & Rahm 2020) -> polar droplets, gels or single-macromolecule "cells".

## H-bonds
Nothing special. Needed: orthogonal complementary pairs, strength in the RT window, directionality.
Alternatives: charge, dative (done), shape (done), metal identity (done), sigma-hole (chalcogen, pnictogen,
halogen), pi-acid/pi-base and charge transfer, dipole pairing, radical pairing, reversible covalent pairs
(imine, boronate, disulfide, carbamate in CO2). Screen launched: nonhb/nonhb_letters.py.

## Inorganic information (revisited)
Crystal genes (polytype stacking via screw-dislocation growth; heteroepitaxy as "translation"; weakness:
code lost in fragments without the dislocation), chain-width sequences in biopyriboles, metal-site codes and
Fe-S/Mo-S clusters in halide/thiocyanate/polysulfide melts, GARD composition networks in salt melts,
inorganic backbones with side-group sequence (polyphosphazene from PCl5 + NH4Cl; polysilazanes).
Weak point of all: no known map from sequence to a large, diverse set of folded catalysts.

## Non-H-bond letter screen (GFN2-xTB, ALPB hexane / CS2, 10 docking starts; nonhb/analysis.txt)
- SO2 rows are an xTB artefact (SO2 dimer -128, NMe3.SO2 -85 vs ~-40 exp gas dH): excluded pending DFT.
- Strong pairs: TCNE + NMe3 -47, TCNE + pyridine -42 (charge transfer); PCl3/thiadiazole + azine N ~ -18 to -20
  (pnictogen/chalcogen sigma-hole); C6F6 + amines ~ -14; plain aromatics ~0.
- Orthogonality is the problem: sigma-hole donors and pi-acids all act as "acceptors of lone pairs", amines/azines
  as "donors" -> one donor/acceptor axis -> a binary code (TCNE vs amine: NMe3 picks TCNE over the next
  partner by 33 kJ/mol, err ~2e-9 at 200 K). Single contacts can't tell pyridine from NMe3 (gap 5).
- Same as H-bonds: multi-letter alphabets come from PATTERNS of directional donor/acceptor sites on one face.
  Any directional interaction can do that. Next: 2-3-site sigma-hole / CT patterns, DFT check of top pairs.
