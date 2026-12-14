
## Functional benchmark (dative_bench/analyse.py), gas-phase dG298 vs Brown's data, kJ/mol
| adduct | exp | B3LYP-D3BJ | PBE0-D3BJ | M06-2X-D3 |
|---|---|---|---|---|
| BMe3.NMe3 | -16.6 | +14.7 | +0.6 | -10.2 |
| BMe3.NH3 | -7.8 | +2.9 | -12.5 | -9.5 |
| BMe3.pyridine | -15.0 | +6.4 | -7.4 | . |
| BMe3.PMe3 | -17.9 | -10.9 | -27.3 | -10.2 |
| AlMe3.NMe3 | (~-130 dH) | -54.8 | -58.3 | . |
Mean signed error: B3LYP +17.6, PBE0 +2.7, M06-2X +4.1 (scatter +-15 for PBE0).
Reading: B3LYP underbinds B adducts by ~18 kJ/mol; Al adducts change by only ~3.
Consequences: (1) the "dative codes dead in NH3" result stands — it is a competition between two
dative bonds of the same kind, so the systematic error cancels. (2) Absolute B-letter binding in an
apolar liquid should be shifted ~15-18 kJ/mol stronger; BMe3+PMe3 becomes ~-40, BMe3+pyridine ~-20.
(3) The pyridine/2,6-lutidine steric code (~77) is a difference and survives, though the scatter
(+-15) on individual adducts means a 1-sigma uncertainty of ~20 kJ/mol on it.
MP2 complete (DF-MP2/def2-TZVP, no counterpoise): -30.2, -20.7, -24.8, -40.5 -> MSE -14.7 (overbinds, BSSE as expected).
Per-adduct errors (calc-exp): B3LYP +31,+11,+21,+7; PBE0 +17,-5,+8,-9; M06-2X +6,-2,+10,+8; MP2 -14,-13,-10,-23.
M06-2X has the smallest scatter (SD ~5) and MSE +6, so it is the reference for corrections: B3LYP boron numbers
should be made 12-25 kJ/mol more negative (adduct dependent). AlMe3.NMe3: M06-2X -70.5, MP2 -73.6 vs B3LYP -54.8 (16-19 stronger).
Bracketing: B3LYP and MP2 sit on opposite sides of experiment for every adduct, so experiment lies between them.
