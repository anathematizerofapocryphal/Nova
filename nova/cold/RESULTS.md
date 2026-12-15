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

## 2. Which links fit each solvent's window? (MP2-corrected, 15 Dec ~12:40 UTC; full table in cold/summary_dative.txt)
dG_diss is in kJ/mol at 1 M. Windows from copycycle.req (L 3760, 1e5-yr climate), using three bounds:
- floor_slow: the coordinator's G_dec_min, i.e. ligation as slow as allowed.
- floor_fast: dative ligation is barrierless (diffusion), so the decay floor only has to clear the gap above that.
- ceil_perm: above this, the dissociation half-life is longer than 4.5 Gyr.

| solvent | floor_slow-ceil_perm | floor_fast | pairs inside (strict) | notable near misses |
|---|---|---|---|---|
| N2 77 K | 37.8-43.5 | 17.2 | OMe2-BF3 41.5, SMe2-AlMe3 43.0, SMe2-GaMe3 43.5, MeCN-GaMe3 38.8, OMe2-GaMe3 39.1 | NMe3-BMe3 55.8 (too strong) |
| CH4/C2H6 94 K | 46.3-53.3 | 21.2 | PMe3-BF3 51.4 (CH4); py-BMe3 47.5, PEt3-BMe3 50.7 | quin-BMe3 66.7 (too strong), 26lut-AlMe3 44.4, NMe3-BEt3 43.7 (just under) |
| CH4 111 K | 55.1-63.5 | 25.4 | quin-BMe3 63.1, PEt3-GaMe3 61.9, NEt3-GaMe3 57.5, PMe3-BEt3 56.8, py-BEt3 55.3 | NMe3-BMe3 50.4, MeCN-AlMe3 53.8 |
| C2H6 184 K | 91.6-105.3 | 42.5 | none | NMe3-BF3 91.0, SMe2-BH3 82.4 |

All rows are MP2-corrected (chain5 finished the last 5 pairs). Bulky groups added on BEt3 and GaMe3 open up the CH4 111 K window, which the base set nearly missed. Five links now sit inside it, spread over 55-62 kJ/mol.

What this says:
- BH3 adducts of N, P and S donors are permanent at every temperature here (89-153 kJ/mol). BH3 is only usable as a link at 184 K.
- BMe3 is the natural tuning family. Brown's F-strain effect works in the computation too: going from NMe3 to NEt3 drops gas dH by 25 kJ/mol (B3LYP vs B3LYP; MP2 for NEt3 is pending), and 2,6-lutidine gives no adduct at all. That reproduces his "no complex" findings for both.
- A third check against experiment: py-BMe3 comes out at 62.3 kJ/mol against Brown's 71.1 (-9 kJ/mol).
- A fourth: quin-BMe3 comes out at 84.5 kJ/mol. Brown and Sujishi (1948) measured about 83 kJ/mol (20 kcal/mol). I'm quoting that from memory, so it should be checked against the paper. Across four Brown adducts the corrected composite is within -9 to +1 kJ/mol.
- Bulk therefore tunes a link continuously across the 94-111 K windows (py, quin and PEt3 on BMe3).
- At 77 K the in-window links are the weak Ga/Al/BF3 pairs with ether, thioether or nitrile donors.
- Steric tuning is shown for BMe3. For Al/Ga, bulk lowers dH less (NEt3 vs NMe3, B3LYP vs B3LYP: -16 kJ/mol on Al, -11 on Ga), MP2-corrected: NEt3-AlMe3 still binds strongly (75 kJ/mol at 94 K), and 26lut-AlMe3 drops to 44 at 94 K (above the fast floor only) and 47 at 77 K (just over the N2 ceiling). It still has a GFN2 imaginary mode.

Caveats:
- AlMe3 and GaMe3 are taken as monomers. Real AlMe3 dimerises (about 40 kJ/mol per Al), so free-acid links would be weaker by roughly that much unless bulk prevents dimers. That is one more reason to use bulky Al.
- PMe3-AlMe3, PMe3-GaMe3, OMe2-GaMe3 and 26lut-AlMe3 still have a residual GFN2 imaginary mode (methyl rotor, worth a few kJ/mol).
- Solvation is PCM only. The MP2 correction is about ±8 kJ/mol. Most windows are only 6-14 kJ/mol wide, so any "inside" call is no better than "close".

## 3. Letters: can one set of readers tell letter bases apart and still sit in the window?
The rule: each reader acid must prefer its own letter base over every other letter in the set by at least ddG_min, and every correct pair must lie inside the window.
- Discrimination by itself is easy. The HSAB pairing of soft BH3/BMe3 with SMe2 against hard BF3/AlMe3 with OMe2 gives margins of 16-23 kJ/mol at every temperature, enough even for 184 K (17.8).
- Once each correct pair also has to sit inside the strict window, there is no 2-letter set at any temperature. The contrast comes from bonds that are either too strong (BH3-S, 91) or too weak (BMe3-S, 19).
- With the fast-ligation floor, two sets pass:
  - N2 77 K: {BMe3:SMe2 18.8, BF3:OMe2 41.5}, margin 17.0.
  - C2H6 184 K: {BH3:SMe2 82.4, AlMe3:MeCN 46.5}, margin 18.3, just over 17.8.
- The single-acid "spread" asked for (one reader, several bases) is large: 40-91 kJ/mol. A spread is not enough for copying, though. A copier needs complementarity, meaning each reader prefers its own letter, so the table above uses the stricter test.
- With only 2 letters, the error formula's factor 3 becomes 1, which lowers ddG_min by RT ln 3 (0.7 kJ/mol at 77 K). That doesn't change any of these verdicts.

## 4. Exchange barriers (preliminary, first pair)

NMe3 + Me3B-NMe3, back-side approach. A GFN2 constrained scan drives the new B-N distance from 3.4 to 1.68 Å, followed by B3LYP-D3/def2-SVP/PCM(N2) single points. Energies are relative to the separated reactants:

| new B-N (Å) | 3.40 | 3.10 | 2.90 | 2.79 | 2.49 | 2.08 | 1.78 |
|---|---|---|---|---|---|---|---|
| old B-N (Å) | 1.78 | 1.85 | 1.96 | 3.61 | 3.79 | 3.97 | 4.09 |
| dE (kJ/mol) | -7.2 | 11.1 | 26.4 | 18.7 | 9.6 | -7.3 | -17.3 |

- The old bond stretches only slightly (1.78 → 1.96 Å) and then breaks in one step as the new N reaches about 2.85 Å. Both amines are never bound at once, so this is a concerted interchange with dissociative character, not an associative SN2-like path. That fits a four-coordinate boron that has no room for a fifth donor.
- The electronic hump is about +26 kJ/mol over the separated partners, or +34 over the encounter complex. At B3LYP/SVP the same bond is bound by roughly 50-55 kJ/mol, so exchange beats full dissociation by about 20 kJ/mol here.
- Caveats: this is a driven scan, so the real saddle lies between frames 5 and 6 and the hump is an upper bound. The scan isn't symmetric either (the end complex is 10 kJ/mol lower than the start), which shows the path isn't fully relaxed. B3LYP underbinds this pair by about 20 kJ/mol, and no MP2 correction is applied to the TS yet. The proper TS optimisation and free energy at 77 K are running now (exchange.py, then the NMe3/AlMe3 and PMe3/BMe3 pairs).
