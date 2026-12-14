# Measured link-breaking rates used as barrier anchors

## Ester ammonolysis in neat liquid NH3 (25 °C)
Source: Griffin, Atherton & Page, J. Phys. Org. Chem. 26 (2013) 1032, doi:10.1002/poc.3148.
Accepted manuscript: https://eprints.hud.ac.uk/id/eprint/25459/ (Tables 1 and 2).

| ester | k_obs (s^-1, 25 °C) | t1/2 at 25 °C | ΔG‡ 298 K (kJ/mol) | t1/2 at 240 K, ΔS‡ = 0 / −100 J/mol/K |
|---|---|---|---|---|
| methyl benzoate | 1.07e-7 | 75 d | 112.8 | 1.6e4 yr / 850 yr |
| ethyl benzoate | 3.36e-8 | 239 d | 115.7 | 6.6e4 yr / 3.6e3 yr |
| ethyl phenylacetate | 1.81e-7 | 44 d | 111.5 | 8.2e3 yr / 440 yr |
| 2-methoxyethyl phenylacetate | 3.47e-6 | 2 d | 104.2 | 210 yr / 11 yr |

- Ammonium ion (the "acid" of liquid NH3) catalyses: k_NH4+ = 2.80e-6 M^-1 s^-1 for 2-methoxyethyl benzoate
  (k0 = 3.31e-7 s^-1), so 0.1 M NH4+ roughly doubles the rate. Propargyl benzoate: k_NH4+ = 1.90e-3 M^-1 s^-1.
- Rates follow leaving-group acidity (β_lg ≈ −1.2 to −1.3 vs aqueous pKa).
- Activation entropy not reported; the two 240 K columns bracket it.

Reading for the relative kinetic rule (NH3, 240 K): copy step must be ≤ 97 kJ/mol; the link needs
ΔG‡_link − ΔG‡_copy ≥ 28 kJ/mol with no repair. A simple alkyl ester (ΔG‡ ≈ 106–113) passes if the copying
step runs at ≤ about 78–85 kJ/mol, i.e. a copy step of hours to days at 240 K. Alkyl amides are slower still
(no uncatalysed amide ammonolysis is known at these temperatures), so amide links pass easily.
Electron-poor alcohols (activated esters) fall through the floor, which is what you want for fuel, not for links.

## Older qualitative data (Griffin PhD thesis, Huddersfield 2015, Table 3.1.1, citing refs 91-92)
https://eprints.hud.ac.uk/id/eprint/24849/
- ethyl acetate, liquid NH3, 130 °C, 24 h: no reaction.  With NH4Cl: 43 %.
- diethyl malonate, 0 °C, 24 h: 9 %.  With NH4Cl: 79 %.
- Thesis summary: simple aliphatic esters are "very resistant to ammonolysis, even at higher temperatures";
  ammonium salts and metal amides (KNH2) both accelerate it.
"No reaction" at 130 °C for 24 h means k < ~1e-6 s^-1 at 403 K, i.e. ΔG‡ > ~146 kJ/mol for an unactivated
acetate. So a plain aliphatic ester link in NH3 is effectively permanent; the acid (NH4+) and base (NH2-) of
the solvent are the switches that make it breakable on demand, which is useful for recycling.
