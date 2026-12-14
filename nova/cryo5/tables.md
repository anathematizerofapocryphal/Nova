## Calibration of cohesive energy (GFN-FF 16-molecule clusters, interaction energy per molecule)
E_coh(exp) = 0.362 * E_int(GFN-FF) + 23.54 kJ/mol, rms 5.8 kJ/mol over 12 liquids; V_m = 1.817 * V_vdW, rms 4.0 cm3/mol
| liquid | E_int GFN-FF | E_coh exp | E_coh fit | delta exp | delta fit |
|---|---|---|---|---|---|
| hexane | 18.7 | 29.2 | 30.3 | 14.9 | 15.7 |
| cyclohexane | 15.8 | 30.7 | 29.3 | 16.8 | 16.3 |
| benzene | 26.0 | 31.6 | 33.0 | 18.8 | 19.1 |
| toluene | 27.7 | 35.4 | 33.6 | 18.2 | 17.6 |
| acetone | 36.8 | 29.6 | 36.9 | 20.0 | 22.8 |
| acetonitrile | 32.9 | 31.3 | 35.5 | 24.4 | 26.5 |
| pyridine | 34.4 | 38.4 | 36.0 | 21.8 | 20.5 |
| methanol | 29.8 | 35.7 | 34.3 | 29.6 | 29.1 |
| ethanol | 29.6 | 41.1 | 34.3 | 26.5 | 24.1 |
| dmso | 38.1 | 50.8 | 37.3 | 26.7 | 21.8 |
| etoac | 44.0 | 32.3 | 39.5 | 18.1 | 20.1 |
| cs2 | 21.3 | 25.2 | 31.3 | 20.5 | 23.3 |

## Solvents (CoolProp saturated liquid; S8 estimated)
| solvent | T K | rho g/cm3 | V_m cm3/mol | delta MPa^0.5 |
|---|---|---|---|---|
| N2 77K | 77 | 0.808 | 34.7 | 11.9 |
| CH4 111K | 111 | 0.423 | 37.9 | 13.9 |
| C2H6 184K | 184 | 0.545 | 55.2 | 15.5 |
| CO2 220K | 220 | 1.166 | 37.7 | 18.8 |
| CO2 250K | 250 | 1.046 | 42.1 | 15.9 |
| CO2 280K | 280 | 0.884 | 49.8 | 11.7 |
| NH3 240K | 240 | 0.681 | 25.0 | 29.2 |
| S8 400K | 400 | 1.790 | 143.3 | 25.6 |

## Per-solvent calibration (Hildebrand regular solution + binary parameter l12)
| solvent | calibrant | T K | x obs | x ideal | delta1 at T | delta2 | l12 | source |
|---|---|---|---|---|---|---|---|---|
| N2 77K | CO2(s) | 77.0 | 3.25e-06 | 1.14e-04 | 11.9 | 19.1 | 0.023 | Southampton (eprints 461197), T assumed 77 K |
| CH4 111K | CO2(s) | 111.7 | 1.08e-04 | 9.06e-03 | 13.8 | 19.1 | 0.157 | Southampton binary value, T assumed 111.7 K |
| C2H6 184K | benzene(s) | 94.0 | 1.10e-05 | 2.32e-04 | 19.1 | 18.8 | 0.037 | Malaska & Hodyss (JPL), 2.37e-4 mmol/cm3 at 94 K |
No measured point found for liquid CO2 or liquid S8: they are given as a range, l12 = 0.023 (optimistic) to 0.157 (pessimistic). Molten salt: regular-solution theory does not apply (ionic melt); see MD.

## Estimated mole-fraction solubility, log10 x (regular solution + per-solvent l12; amorphous solute a=1 / crystalline a from Walden rule with Tm=350 K; CO2 and S8 as pessimistic..optimistic range; NH3 uses the smallest l12, H-bonding not captured)
| solute | M | V_m | delta | rho g/cm3 | N2 77K | CH4 111K | C2H6 184K | CO2 220K | CO2 250K | CO2 280K | NH3 240K | S8 400K |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| L_a_isobutane | 58 | 86 | 18.2 | 0.68 | -2.8 / -13.3 | -3.9 / -10.3 | -0.7 / -3.3 | -2.2..-0.3 / -3.9..-2.1 | -1.7..-0.3 / -2.9..-1.5 | -1.7..-0.8 / -2.5..-1.6 | -2.7 / -4.1 | -2.2..-0.8 / -2.2..-0.8 |
| L_s_methanethiol | 48 | 51 | 24.9 | 0.95 | -6.2 / -16.7 | -5.5 / -11.9 | -1.7 / -4.4 | -2.2..-0.7 / -4.0..-2.4 | -2.2..-1.0 / -3.4..-2.2 | -2.5..-1.8 / -3.3..-2.5 | -0.6 / -1.9 | -1.3..-0.2 / -1.3..-0.2 |

Flory-Huggins variant (amorphous solute), log10 x:
| solute | N2 77K | CH4 111K | C2H6 184K | CO2 220K | CO2 250K | CO2 280K | NH3 240K | S8 400K |
|---|---|---|---|---|---|---|---|---|
| L_a_isobutane | -2.6 | -3.7 | -0.6 | -0.1 | -0.2 | -0.7 | -2.2 | -0.8 |
| L_s_methanethiol | -6.2 | -5.5 | -1.7 | -0.7 | -1.0 | -1.8 | -0.4 | -0.0 |

## Density (Bains criterion) and sedimentation Peclet number for a 1 um cell (r = 0.5 um)
Pe = (4pi/3) * drho * g * r^4 / kT (viscosity cancels); cell = 30 vol% nova 4-mer polymer in the solvent.
