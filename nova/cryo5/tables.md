## Calibration of cohesive energy (GFN-FF 16-molecule clusters, interaction energy per molecule)
E_coh(exp) = 0.940 * E_int(GFN-FF) + 5.65 kJ/mol, rms 6.2 kJ/mol over 14 liquids; V_m = 1.784 * V_vdW, rms 4.6 cm3/mol
| liquid | E_int GFN-FF | E_coh exp | E_coh fit | delta exp | delta fit |
|---|---|---|---|---|---|
| hexane | 21.6 | 29.2 | 26.0 | 14.9 | 14.7 |
| cyclohexane | 20.0 | 30.7 | 24.5 | 16.8 | 15.0 |
| benzene | 26.3 | 31.6 | 30.3 | 18.8 | 18.5 |
| toluene | 30.3 | 35.4 | 34.1 | 18.2 | 17.9 |
| acetone | 35.6 | 29.6 | 39.1 | 20.0 | 23.7 |
| acetonitrile | 31.1 | 31.3 | 34.9 | 24.4 | 26.5 |
| pyridine | 35.0 | 38.4 | 38.5 | 21.8 | 21.4 |
| methanol | 30.4 | 35.7 | 34.2 | 29.6 | 29.3 |
| ethanol | 32.4 | 41.1 | 36.1 | 26.5 | 24.9 |
| dmso | 37.5 | 50.8 | 40.9 | 26.7 | 23.0 |
| tep | 78.7 | 85.0 | 79.7 | 22.3 | 21.0 |
| ccl4 | 33.6 | 30.8 | 37.3 | 17.8 | 19.7 |
| etoac | 42.9 | 32.3 | 46.0 | 18.1 | 21.9 |
| cs2 | 21.1 | 25.2 | 25.5 | 20.5 | 21.3 |
Proportional alternative: E_coh(exp) = 1.082 * E_int, rms 6.6 kJ/mol on the same liquids.

## Check on polymers with known delta (methyl-capped 4-mers, same cluster protocol)
| polymer | E_int | delta linear | delta proportional | delta exp (range) |
|---|---|---|---|---|
| PE | 38 | 14.7 | 14.6 | 16.5 (15.8-17.1) |
rms error: linear 1.8, proportional 1.9 MPa^0.5 -> using **linear** (1 of 4 polymers done).

## Solvents (CoolProp saturated liquid; S8 estimated)
| solvent | T K | rho g/cm3 | V_m cm3/mol | delta MPa^0.5 |
|---|---|---|---|---|
| N2 77K | 77 | 0.808 | 34.7 | 11.9 |
| CH4 111K | 111 | 0.423 | 37.9 | 13.9 |
| C2H6 94K | 94 | 0.648 | 46.4 | 19.1 |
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
Applied l12 range per solvent (the CO2-based CH4 value above is not used for hydrocarbon-like solutes):
- N2 77K: 0.020 to 0.160, unpinned (CO2 point not representative; N2-alkane poorly miscible)
- CH4 111K: 0.000 to 0.040, pinned ~0.02 (alkyl/aromatic data)
- C2H6 94K: -0.010 to 0.040, pinned ~0.02
- C2H6 184K: -0.010 to 0.040, pinned ~0.02 (94 K data)
- CO2 220K: 0.156 to 0.172, pinned ~0.16 (CO2-hydrocarbon)
- CO2 250K: 0.156 to 0.172, pinned ~0.16
- CO2 280K: 0.156 to 0.172, pinned ~0.16
- NH3 240K: 0.000 to 0.000, l12 = 0, H-bonding not captured
- S8 400K: 0.000 to 0.160, unpinned
Molten salt: regular-solution theory does not apply (ionic melt); see MD.

## Estimated mole-fraction solubility, log10 x (regular solution + per-solvent l12; amorphous solute a=1 / crystalline a from Walden rule with Tm=350 K; l12 range per solvent as listed above)
The crystalline numbers are ILLUSTRATIVE only: Tm = 350 K is assumed for every solute, not measured. NH3 is left out: regular-solution theory cannot handle H-bonding.
Each cell: x at the high..low l12 of that solvent, amorphous / crystalline. delta from the linear fit; delta_lin / delta_prop give both extrapolations.
| solute | M | V_m | delta | delta_lin / delta_prop | rho g/cm3 | N2 77K | CH4 111K | C2H6 94K | C2H6 184K | CO2 220K | CO2 250K | CO2 280K | S8 400K |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| L_a_isobutane | 58 | 84 | 15.2 | 15.2 / 13.7 | 0.69 | -3.9..-1.0 / -14.4..-11.5 | -0.7..-0.1 / -7.1..-6.4 | -1.8..-0.5 / -9.9..-8.5 | -0.5..0.1 / -3.1..-2.6 | -2.2..-2.0 / -4.0..-3.8 | -1.5..-1.3 / -2.7..-2.5 | -1.1..-1.1 / -1.9..-1.8 | -2.6..-1.2 / -2.6..-1.2 |
| L_b_4Me-imidazole | 82 | 87 | 26.8 | 26.8 / 27.5 | 0.94 | -19.2..-13.9 / -29.6..-24.3 | -8.1..-6.9 / -14.5..-13.2 | -4.9..-2.4 / -12.9..-10.4 | -4.0..-3.0 / -6.7..-5.7 | -4.9..-4.6 / -6.7..-6.3 | -4.8..-4.6 / -6.0..-5.8 | -5.5..-5.3 / -6.2..-6.0 | -2.5..-0.0 / -2.5..-0.0 |
| L_s_methanethiol | 48 | 50 | 22.7 | 22.7 / 21.5 | 0.96 | -6.8..-4.3 / -17.3..-14.7 | -2.4..-1.8 / -8.8..-8.2 | -1.3..-0.1 / -9.3..-8.1 | -1.1..-0.6 / -3.8..-3.3 | -1.9..-1.8 / -3.7..-3.5 | -1.8..-1.7 / -3.0..-2.8 | -2.0..-1.9 / -2.7..-2.6 | -1.3..-0.1 / -1.3..-0.1 |
| mono_aminoborane | 115 | 157 | 14.3 | 14.3 / 13.9 | 0.73 | -6.4..-1.3 / -16.9..-11.8 | -1.2..-0.0 / -7.5..-6.4 | -3.9..-1.5 / -12.0..-9.6 | -0.9..0.1 / -3.5..-2.5 | -4.2..-3.9 / -6.0..-5.6 | -2.7..-2.4 / -3.8..-3.6 | -1.9..-1.7 / -2.6..-2.5 | -5.0..-2.6 / -5.0..-2.6 |
| mono_phosphazene | 147 | 176 | 15.7 | 15.7 / 15.7 | 0.84 | -8.8..-2.6 / -19.3..-13.0 | -1.7..-0.3 / -8.1..-6.6 | -3.5..-0.6 / -11.5..-8.6 | -1.0..0.2 / -3.6..-2.4 | -4.6..-4.2 / -6.4..-6.0 | -3.2..-2.9 / -4.3..-4.0 | -2.6..-2.4 / -3.3..-3.1 | -5.2..-2.2 / -5.2..-2.2 |
| mono_phosphoramidate | 179 | 192 | 19.8 | 19.8 / 20.4 | 0.93 | -17.9..-9.3 / -28.4..-19.7 | -5.2..-3.2 / -11.5..-9.5 | -3.3..0.8 / -11.3..-7.3 | -2.4..-0.7 / -5.0..-3.4 | -5.9..-5.4 / -7.6..-7.1 | -5.0..-4.6 / -6.1..-5.7 | -5.2..-4.9 / -5.9..-5.7 | -4.9..-0.8 / -4.9..-0.8 |
| mono_thiazyl_phos | 224 | 235 | 18.2 | 18.2 / 18.9 | 0.96 | -17.4..-7.7 / -27.9..-18.2 | -4.3..-2.1 / -10.7..-8.5 | -3.7..0.8 / -11.8..-7.2 | -2.0..-0.1 / -4.7..-2.8 | -6.6..-6.0 / -8.3..-7.7 | -5.2..-4.7 / -6.3..-5.9 | -5.1..-4.8 / -5.8..-5.5 | -6.2..-1.6 / -6.2..-1.6 |
| tet_aminoborane | 367 | 412 | 18.0 | 18.0 / 18.9 | 0.89 | -29.3..-12.5 / -39.8..-23.0 | -7.1..-3.3 / -13.5..-9.6 | -6.6..1.3 / -14.6..-6.8 | -3.3..-0.1 / -6.0..-2.7 | -11.4..-10.4 / -13.2..-12.1 | -8.8..-8.0 / -10.0..-9.2 | -8.6..-8.0 / -9.3..-8.8 | -11.0..-3.1 / -11.0..-3.1 |
| tet_mixPA_BN_one | 431 | 447 | 21.2 | 21.2 / 22.4 | 0.97 | -50.4..-28.9 / -60.8..-39.4 | -16.2..-11.2 / -22.5..-17.6 | -9.1..1.0 / -17.1..-7.1 | -7.5..-3.3 / -10.1..-6.0 | -15.1..-13.8 / -16.9..-15.5 | -13.4..-12.4 / -14.6..-13.6 | -14.6..-13.9 / -15.3..-14.6 | -11.2..-1.1 / -11.2..-1.1 |
| tet_phosphazene | 495 | 487 | 18.5 | 18.5 / 19.6 | 1.02 | -37.8..-17.3 / -48.3..-27.8 | -9.7..-5.0 / -16.1..-11.4 | -7.8..1.8 / -15.8..-6.2 | -4.5..-0.5 / -7.2..-3.2 | -13.9..-12.6 / -15.6..-14.3 | -11.0..-10.1 / -12.2..-11.3 | -11.0..-10.4 / -11.8..-11.1 | -12.8..-3.1 / -12.8..-3.1 |
| tet_phosphoramidate | 623 | 552 | 22.7 | 22.7 / 24.1 | 1.13 | -75.4..-47.0 / -85.9..-57.5 | -26.6..-20.1 / -32.9..-26.4 | -14.5..-1.2 / -22.5..-9.2 | -12.5..-7.0 / -15.2..-9.7 | -21.2..-19.4 / -22.9..-21.1 | -19.6..-18.2 / -20.7..-19.4 | -21.7..-20.8 / -22.5..-21.6 | -14.0..-0.6 / -14.0..-0.6 |

Flory-Huggins variant (amorphous solute), log10 x:
| solute | N2 77K | CH4 111K | C2H6 94K | C2H6 184K | CO2 220K | CO2 250K | CO2 280K | S8 400K |
|---|---|---|---|---|---|---|---|---|
| L_a_isobutane | -2.2 | -0.2 | -1.0 | -0.1 | -1.9 | -1.3 | -1.0 | -1.8 |
| L_b_4Me-imidazole | -16.2 | -7.3 | -3.5 | -3.5 | -4.6 | -4.6 | -5.3 | -1.2 |
| L_s_methanethiol | -5.5 | -2.1 | -0.7 | -0.9 | -1.8 | -1.7 | -1.9 | -0.5 |
| mono_aminoborane | -3.0 | 0.1 | -2.2 | -0.0 | -3.3 | -1.9 | -1.4 | -3.8 |
| mono_phosphazene | -4.6 | -0.1 | -1.4 | 0.1 | -3.5 | -2.2 | -1.9 | -3.7 |
| mono_phosphoramidate | -12.4 | -3.1 | -0.5 | -1.0 | -4.6 | -3.9 | -4.4 | -2.9 |
| mono_thiazyl_phos | -10.9 | -1.8 | -0.4 | -0.3 | -4.8 | -3.7 | -4.0 | -3.9 |
| tet_aminoborane | -17.3 | -1.9 | -0.2 | 0.2 | -7.6 | -5.6 | -6.1 | -6.7 |
| tet_mixPA_BN_one | -35.6 | -10.1 | -1.3 | -3.2 | -10.8 | -9.8 | -11.7 | -5.7 |
| tet_phosphazene | -23.1 | -3.3 | 0.1 | -0.1 | -9.2 | -7.0 | -7.9 | -7.5 |
| tet_phosphoramidate | -55.9 | -18.6 | -4.2 | -6.8 | -15.5 | -14.7 | -17.9 | -6.6 |

## SMD (B3LYP/def2-SVP, GFN2 gas geometry) solvation free energy gas->solvent, kJ/mol (1 M -> 1 M)
N2 (77 K), CH4 (111 K) and S8 columns are QUALITATIVE: the SMD non-electrostatic (CDS) terms were fitted at 298 K, so at 77-111 K they are extrapolated by about 200 K, and S8 (n 1.87, surface tension 86 mN/m) lies outside the SMD training set.
| solute | N2_77K | CH4_111K | C2H6_184K | CO2_250K | S8_400K | NH3_240K | dG(NH3->CH4) | dG(NH3->N2) |
|---|---|---|---|---|---|---|---|---|
| L_a_isobutane | -10.2 | -10.2 | -9.7 | -10.8 | -2.8 | -2.9 | -7.2 | -7.3 |
| L_b_4Me-imidazole | -22.7 | -25.9 | -26.5 | -25.4 | -32.2 | -38.2 | 12.3 | 15.5 |
| L_p_acetonitrile | -7.8 | -9.8 | -10.1 | -9.5 | -11.2 | -20.5 | 10.7 | 12.7 |
| L_s_methanethiol | -7.8 | -8.4 | -8.3 | -8.7 | -5.6 | -9.8 | 1.4 | 2.0 |
| mono_aminoborane | -20.2 | -23.0 | -23.1 | -23.3 | -21.6 | -38.0 | 15.0 | 17.7 |
| mono_phosphazene | -17.2 | -18.5 | -18.1 | -19.3 | -10.1 | -22.8 | 4.2 | 5.6 |
| mono_phosphoramidate | -21.9 | -23.8 | -23.5 | -25.0 | -16.7 | -34.1 | 10.3 | 12.1 |
| mono_thiazyl_phos | -21.4 | -24.0 | -23.8 | -25.0 | -16.5 | -40.1 | 16.1 | 18.7 |
| tet_aminoborane.partial | - | - | - | - | - | - | - | - |
| tet_phosphazene.partial | - | - | - | - | - | - | - | - |
| tet_phosphoramidate.partial | - | - | - | - | - | - | - | - |

## Density (Bains criterion) and sedimentation Peclet number for a 1 um cell (r = 0.5 um)
Pe = (4pi/3) * drho * g * r^4 / kT (viscosity cancels); cell = 30 vol% nova 4-mer polymer in the solvent.
Polymer density from calibrated V_m of the 4-mers: 1.13, 0.89, 1.02, 0.97 g/cm3 (mean 1.00)
| solvent | rho solvent | rho polymer / rho solvent | Pe Earth (g 9.81) | Pe Titan (g 1.35) |
|---|---|---|---|---|
| N2 77K | 0.81 | 1.24 | 0.14 | 0.02 |
| CH4 111K | 0.42 | 2.36 | 0.29 | 0.04 |
| C2H6 94K | 0.65 | 1.55 | 0.21 | 0.03 |
| C2H6 184K | 0.54 | 1.84 | 0.14 | 0.02 |
| CO2 220K | 1.17 | 0.86 | -0.04 | -0.01 |
| CO2 250K | 1.05 | 0.96 | -0.01 | -0.00 |
| CO2 280K | 0.88 | 1.13 | 0.02 | 0.00 |
| NH3 240K | 0.68 | 1.47 | 0.07 | 0.01 |
| S8 400K | 1.79 | 0.56 | -0.11 | -0.02 |
| LiKNO3 420K | 1.90 | 0.53 | -0.12 | -0.02 |
