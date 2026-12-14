# Experiments on "life-type processes" in liquid NH3

Source: J. Griffin, "A Study of Life-type Processes in Liquid Ammonia", PhD thesis, University of Huddersfield (2015),
https://eprints.hud.ac.uk/id/eprint/24849/ (open access). Ester kinetics also published as Griffin, Atherton & Page,
J. Phys. Org. Chem. 26 (2013) 1032.

What it found, and what it means for the nova design:

1. **Ester links.** Alkyl benzoates/phenylacetates ammonolyse at 25 °C with k = 3e-8 to 3e-6 s^-1. Plain aliphatic esters
   are far slower (ethyl acetate: no reaction at 130 °C in 24 h). NH4+ (the solvent's acid) and KNH2 (its base) catalyse.
   -> ester and amide links between units survive in NH3; NH4+/NH2- act as on-demand cutters. See solvolysis/kinetics_lit.md.

2. **Ionic surfactants do not form micelles in NH3.** Conductance shows ion pairing (neutral, non-conducting pairs, some
   dimers/trimers), not micellisation. The low dielectric (22 at 240 K) can't screen head-group repulsion and
   lets ions pair instead.
   -> independent experimental support for the Manning/ion-pairing correction: charge-based reading and charge-stabilised
   assemblies are weak in NH3. Neutral or zwitterionic heads are the way to go.

3. **Neutral perfluoroalkyl amides do form micelles in NH3** (19F NMR; cmc follows Klevens' rule: longer tail, lower cmc;
   fluorous core, amide heads facing NH3). The micelles also **catalyse ester ammonolysis**, probably by stabilising the
   zwitterionic tetrahedral intermediate.
   -> solvophobic assembly works in NH3 for neutral amphiphiles, and a self-assembled aggregate already acts as a crude
   catalyst. Plain alkyl amides were not testable (the NH3 NMR peak swamped them) — open question, but they are the
   abiotically plausible ones.

4. **An Earth enzyme works in NH3.** Candida antarctica lipase B catalyses triglyceride ammonolysis in neat liquid NH3, with
   the biggest gains on long-chain (poorly soluble) substrates, where the uncatalysed reaction is slow because it occurs
   at a phase boundary.
   -> a folded polyamide catalyst can keep enough structure in NH3 to work. That is the strongest available evidence
   that an amide-linked "nova protein" in NH3 is not fanciful. It also shows a reaction running at an oil/NH3 phase
   boundary, the compartment idea in the design.

Caveats: 25 °C under pressure, not 240 K; CALB is a notoriously robust enzyme (also works in organic solvents), so this
shows possibility, not typical behaviour; only one enzyme tested.
