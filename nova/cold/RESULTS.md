# Cold-liquid track (ws7-cold, Container 7)

## 1. Validation of the dative composite (15 Dec ~04:40 UTC)
Composite: B3LYP-D3BJ/def2-TZVP // GFN2, GFN2 RRHO. Gas dH(298) for dissociation, compared with H.C. Brown's gas-phase values:

| pair | calc | exp | error |
|---|---|---|---|
| Me3N-BMe3 | 52.0 | 73.6 | -21.6 |
| Me3P-BMe3 | 66.6 | 69.0 | -2.4 |

The amine error is over the 15 kJ/mol limit, and the order is reversed: the composite makes P bind more strongly than N, but experiment says N > P.
The GFN2 B-N distance (1.72 A) is close to the gas electron-diffraction value (about 1.70 A), so geometry is probably not the main cause.
B3LYP is known to underbind crowded dative bonds, and D3 only partly fixes that. A check is running: DF-MP2 / SCS-MP2 / B3LYP-D3, all def2-TZVP and counterpoise-corrected, at the same geometries (cold/val_mp2.py -> val_mp2.txt).
Until that is in, read every BMe3 amine number as possibly up to about 20 kJ/mol too low. BH3 adducts are probably affected less (less steric crowding), but that hasn't been checked.
I haven't re-checked the Brown values against the primary papers (JACS 1940s-50s). They are the textbook numbers.

### Method check result (06:30 UTC; cold/val_mp2.txt)
Gas dH(298), kJ/mol, def2-TZVP, same GFN2 geometries, GFN2 thermal terms:

| method | Me3N-BMe3 (exp 73.6) | Me3P-BMe3 (exp 69.0) |
|---|---|---|
| B3LYP-D3BJ, raw (the composite) | 52.0 | 66.6 |
| B3LYP-D3BJ, CP | 48.8 | 63.8 |
| DF-MP2, raw | 97.1 | 96.3 |
| **DF-MP2, CP** | **71.1 (-2.5)** | **70.3 (+1.3)** |
| SCS-MP2, CP | 51.6 | 50.8 |

CP-MP2 gets both values and the N > P order right. B3LYP-D3 underbinds the amine adduct by about 20 kJ/mol.
How much to trust that:
- The MP2 BSSE is large (26 kJ/mol at TZVP). Full CP at triple-zeta usually underbinds a bit and raw MP2 overbinds, so part of this agreement is probably error cancellation.
- Two reference points are not a benchmark.

Decision: use CP-MP2/TZVP as a per-pair correction on top of the composite: corr = dE(CP-MP2) - dE(B3LYP-D3), with the thermal and solvation terms unchanged. cold/mp2_corr.py computes it for all 25 base pairs and 14 bulky pairs, and dative_window.py applies it automatically (USE_MP2=0 switches it off). Read the uncertainty on the corrected dG as roughly ±8 kJ/mol.
