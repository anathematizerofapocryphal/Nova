## Calibration of cohesive energy (GFN-FF 16-molecule clusters, interaction energy per molecule)
E_coh(exp) = 0.474 * E_int(GFN-FF) + 21.82 kJ/mol, rms 6.4 kJ/mol over 7 liquids; V_m = 1.839 * V_vdW, rms 4.6 cm3/mol
| liquid | E_int GFN-FF | E_coh exp | E_coh fit | delta exp | delta fit |
|---|---|---|---|---|---|
| hexane | 18.7 | 29.2 | 30.7 | 14.9 | 15.7 |
| cyclohexane | 15.8 | 30.7 | 29.3 | 16.8 | 16.2 |
| acetone | 36.8 | 29.6 | 39.3 | 20.0 | 23.4 |
| acetonitrile | 32.9 | 31.3 | 37.4 | 24.4 | 27.0 |
| methanol | 29.8 | 35.7 | 35.9 | 29.6 | 29.5 |
| ethanol | 29.6 | 41.1 | 35.9 | 26.5 | 24.5 |
| dmso | 38.1 | 50.8 | 39.9 | 26.7 | 22.4 |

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

Calibration: benzene in ethane at 94 K, x_obs = 1.10e-05; ideal x = 2.32e-04; delta(ethane, 94 K) = 19.1; fitted binary parameter l12 = 0.037 (term 2*l12*d1*d2 added to (d1-d2)^2; applied to every solute/solvent pair)

## Estimated mole-fraction solubility, log10 x (regular solution + l12; amorphous solute a=1 / crystalline a from Walden rule with Tm=350 K)
| solute | M | V_m | delta | rho g/cm3 | N2 77K | CH4 111K | C2H6 184K | CO2 220K | CO2 250K | CO2 280K | NH3 240K | S8 400K |
|---|---|---|---|---|---|---|---|---|---|---|---|---|

Flory-Huggins variant (amorphous solute), log10 x:
| solute | N2 77K | CH4 111K | C2H6 184K | CO2 220K | CO2 250K | CO2 280K | NH3 240K | S8 400K |
|---|---|---|---|---|---|---|---|---|

## Density (Bains criterion) and sedimentation Peclet number for a 1 um cell (r = 0.5 um)
Pe = (4pi/3) * drho * g * r^4 / kT (viscosity cancels); cell = 30 vol% nova 4-mer polymer in the solvent.
