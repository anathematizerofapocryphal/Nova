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
| PDMS | 73 | 14.7 | 15.2 | 15.0 (14.9-15.6) |
| PMMA | 123 | 16.8 | 17.6 | 19.0 (18.6-19.4) |
| nylon6 | 215 | 19.1 | 20.2 | 25.0 (22.0-28.0) |
rms error: linear 3.3, proportional 2.7 MPa^0.5 -> using **proportional** (4 of 4 polymers done).

## Solvents (CoolProp saturated liquid; S8 estimated)
| solvent | T K | rho g/cm3 | V_m cm3/mol | delta MPa^0.5 |
|---|---|---|---|---|
| N2 77K | 77 | 0.808 | 34.7 | 11.9 |
| CH4 94K | 94 | 0.447 | 35.9 | 14.8 |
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
- CH4 94K: 0.000 to 0.040, pinned ~0.02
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
Each cell: x at the high..low l12 of that solvent, amorphous / crystalline. delta from the proportional fit; delta_lin / delta_prop give both extrapolations.
| solute | M | V_m | delta | delta_lin / delta_prop | rho g/cm3 | N2 77K | CH4 94K | CH4 111K | C2H6 94K | C2H6 184K | CO2 220K | CO2 250K | CO2 280K | S8 400K |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| L_a_isobutane | 58 | 84 | 13.7 | 15.2 / 13.7 | 0.69 | -3.2..-0.5 / -13.6..-11.0 | -0.8..-0.1 / -8.9..-8.1 | -0.6..-0.0 / -7.0..-6.4 | -2.4..-1.1 / -10.4..-9.2 | -0.5..0.0 / -3.1..-2.6 | -2.3..-2.1 / -4.0..-3.9 | -1.4..-1.3 / -2.6..-2.5 | -0.9..-0.8 / -1.7..-1.6 | -2.8..-1.5 / -2.8..-1.5 |
| L_b_4Me-imidazole | 82 | 87 | 27.5 | 26.8 / 27.5 | 0.94 | -20.4..-15.0 / -30.9..-25.5 | -9.3..-7.7 / -17.4..-15.8 | -8.8..-7.6 / -15.2..-13.9 | -5.4..-2.9 / -13.4..-10.9 | -4.4..-3.4 / -7.1..-6.0 | -5.2..-4.9 / -7.0..-6.6 | -5.2..-4.9 / -6.3..-6.1 | -5.8..-5.7 / -6.6..-6.4 | -2.6..-0.0 / -2.6..-0.0 |
| L_s_methanethiol | 48 | 50 | 21.5 | 22.7 / 21.5 | 0.96 | -5.9..-3.4 / -16.3..-13.9 | -1.9..-1.2 / -10.0..-9.3 | -1.9..-1.4 / -8.3..-7.7 | -1.1..0.1 / -9.1..-8.0 | -0.9..-0.4 / -3.6..-3.1 | -1.7..-1.6 / -3.5..-3.3 | -1.6..-1.4 / -2.7..-2.6 | -1.7..-1.6 / -2.4..-2.4 | -1.3..-0.1 / -1.3..-0.1 |
| mono_aminoborane | 115 | 157 | 13.9 | 14.3 / 13.9 | 0.73 | -6.1..-1.1 / -16.6..-11.6 | -1.5..-0.1 / -9.5..-8.1 | -1.1..-0.0 / -7.5..-6.4 | -4.2..-1.9 / -12.2..-9.9 | -0.9..0.1 / -3.5..-2.6 | -4.3..-3.9 / -6.0..-5.7 | -2.6..-2.4 / -3.8..-3.6 | -1.8..-1.6 / -2.5..-2.4 | -5.1..-2.8 / -5.1..-2.8 |
| mono_phosphazene | 147 | 176 | 15.7 | 15.7 / 15.7 | 0.84 | -8.8..-2.6 / -19.3..-13.0 | -1.9..-0.1 / -9.9..-8.1 | -1.7..-0.3 / -8.1..-6.6 | -3.5..-0.6 / -11.5..-8.6 | -1.0..0.2 / -3.6..-2.4 | -4.6..-4.2 / -6.4..-6.0 | -3.2..-2.9 / -4.3..-4.0 | -2.6..-2.4 / -3.3..-3.1 | -5.2..-2.2 / -5.2..-2.2 |
| mono_phosphoramidate | 179 | 192 | 20.4 | 19.8 / 20.4 | 0.93 | -19.6..-10.7 / -30.1..-21.1 | -6.0..-3.4 / -14.0..-11.4 | -6.0..-3.9 / -12.3..-10.3 | -3.5..0.7 / -11.6..-7.4 | -2.7..-1.0 / -5.4..-3.7 | -6.2..-5.6 / -7.9..-7.3 | -5.3..-4.9 / -6.5..-6.1 | -5.7..-5.4 / -6.4..-6.1 | -4.9..-0.7 / -4.9..-0.7 |
| mono_thiazyl_phos | 224 | 235 | 18.9 | 18.2 / 18.9 | 0.96 | -19.1..-9.0 / -29.5..-19.5 | -5.0..-2.1 / -13.1..-10.2 | -5.1..-2.7 / -11.4..-9.1 | -3.8..0.9 / -11.8..-7.1 | -2.3..-0.4 / -5.0..-3.0 | -6.8..-6.2 / -8.5..-7.9 | -5.5..-5.0 / -6.7..-6.2 | -5.6..-5.2 / -6.3..-6.0 | -6.1..-1.4 / -6.1..-1.4 |
| tet_aminoborane | 367 | 412 | 18.9 | 18.0 / 18.9 | 0.89 | -33.5..-15.9 / -44.0..-26.3 | -8.9..-3.8 / -16.9..-11.8 | -8.9..-4.8 / -15.2..-11.2 | -6.6..1.6 / -14.7..-6.4 | -4.1..-0.7 / -6.7..-3.3 | -11.9..-10.8 / -13.7..-12.6 | -9.6..-8.8 / -10.8..-10.0 | -9.8..-9.2 / -10.5..-9.9 | -10.7..-2.4 / -10.7..-2.4 |
| tet_mixPA_BN_one | 431 | 447 | 22.4 | 21.2 / 22.4 | 0.97 | -59.1..-36.4 / -69.5..-46.8 | -20.9..-14.3 / -28.9..-22.3 | -20.5..-15.3 / -26.9..-21.7 | -11.2..-0.6 / -19.2..-8.6 | -9.6..-5.2 / -12.3..-7.9 | -16.7..-15.3 / -18.5..-17.1 | -15.4..-14.3 / -16.6..-15.5 | -17.0..-16.3 / -17.8..-17.1 | -11.3..-0.6 / -11.3..-0.6 |
| tet_phosphazene | 495 | 487 | 19.6 | 18.5 / 19.6 | 1.02 | -43.9..-22.2 / -54.3..-32.7 | -12.4..-6.1 / -20.4..-14.1 | -12.4..-7.4 / -18.8..-13.8 | -8.2..2.0 / -16.2..-6.1 | -5.7..-1.5 / -8.3..-4.1 | -14.7..-13.3 / -16.5..-15.1 | -12.3..-11.2 / -13.4..-12.4 | -12.7..-12.1 / -13.5..-12.8 | -12.5..-2.3 / -12.5..-2.3 |
| tet_phosphoramidate | 623 | 552 | 24.1 | 22.7 / 24.1 | 1.13 | -89.5..-59.3 / -99.0..-69.8 | -35.0..-26.3 / -43.1..-34.3 | -33.9..-27.0 / -40.3..-33.4 | -18.8..-4.7 / -26.8..-12.7 | -16.3..-10.4 / -18.9..-13.1 | -24.0..-22.1 / -25.8..-23.9 | -22.9..-21.5 / -24.0..-22.6 | -25.7..-24.7 / -26.4..-25.5 | -14.4..-0.2 / -14.4..-0.2 |
| tet_thiazyl_phos | 804 | 721 | 18.6 | 17.6 / 18.6 | 1.12 | -56.5..-26.0 / -66.9..-36.5 | -14.6..-5.8 / -22.6..-13.8 | -14.6..-7.6 / -21.0..-14.0 | -11.5..2.7 / -19.5..-5.3 | -6.7..-0.8 / -9.4..-3.5 | -20.6..-18.7 / -22.4..-20.4 | -16.4..-15.0 / -17.6..-16.2 | -16.5..-15.5 / -17.2..-16.3 | -18.9..-4.6 / -18.9..-4.6 |

Flory-Huggins variant (amorphous solute), log10 x:
| solute | N2 77K | CH4 94K | CH4 111K | C2H6 94K | C2H6 184K | CO2 220K | CO2 250K | CO2 280K | S8 400K |
|---|---|---|---|---|---|---|---|---|---|
| L_a_isobutane | -1.6 | -0.2 | -0.1 | -1.6 | -0.2 | -2.0 | -1.2 | -0.8 | -2.1 |
| L_b_4Me-imidazole | -17.5 | -8.3 | -8.0 | -4.0 | -3.8 | -4.9 | -4.9 | -5.7 | -1.3 |
| L_s_methanethiol | -4.6 | -1.6 | -1.6 | -0.5 | -0.7 | -1.6 | -1.5 | -1.7 | -0.5 |
| mono_aminoborane | -2.7 | 0.0 | 0.2 | -2.5 | -0.0 | -3.3 | -1.9 | -1.3 | -3.9 |
| mono_phosphazene | -4.6 | 0.0 | -0.1 | -1.4 | 0.1 | -3.5 | -2.2 | -1.9 | -3.7 |
| mono_phosphoramidate | -13.9 | -3.5 | -3.9 | -0.7 | -1.3 | -4.8 | -4.2 | -4.9 | -2.7 |
| mono_thiazyl_phos | -12.4 | -2.0 | -2.4 | -0.4 | -0.6 | -5.0 | -4.0 | -4.5 | -3.7 |
| tet_aminoborane | -21.0 | -2.8 | -3.6 | -0.0 | -0.4 | -8.1 | -6.4 | -7.2 | -6.2 |
| tet_mixPA_BN_one | -43.7 | -13.7 | -14.3 | -3.1 | -5.3 | -12.4 | -11.7 | -14.2 | -5.5 |
| tet_phosphazene | -28.5 | -4.9 | -5.9 | 0.0 | -1.1 | -10.0 | -8.2 | -9.6 | -6.9 |
| tet_phosphoramidate | -69.1 | -25.6 | -25.7 | -8.1 | -10.4 | -18.3 | -18.0 | -21.9 | -6.6 |
| tet_thiazyl_phos | -34.0 | -3.2 | -4.6 | 0.7 | 0.3 | -13.1 | -9.9 | -11.3 | -10.7 |

## Apolar backbones (methyl-capped 4-mers, residues R = CH2SMe, CH2CN, 2-furyl, isobutyl)
delta from the proportional fit plus the apolar-polymer bias +0.8 MPa^0.5 (mean of PE and PDMS; the polar polymers read 1.4-4.8 low, so a polar link would be underestimated). Flory-Huggins chi = V1[(d1-d2)^2 + 2 l12 d1 d2]/RT with l12 0.02 (CH4, C2H6), 0.16 (CO2), 0.02-0.10 (N2); no entropic 0.34 term. Pass: chi < 0.5 (**bold**). Uncertainty on delta is about +-1.5, i.e. chi +-0.3 to 0.6 in these solvents.
| backbone | E_int | delta | CH4 111K | CH4 94K | C2H6 94K | C2H6 184K | N2 77K | CO2 250K |
|---|---|---|---|---|---|---|---|---|
| A1_siloxane | 128 | 17.5 | 0.95 | 0.82 | 0.95 | 0.55 | 2.15-3.96 | 1.86 |
| A2_carbosilane | 119 | 16.3 | 0.62 | 0.55 | 1.21 | **0.39** | 1.46-3.15 | 1.69 |
| A3_silane | 113 | 17.0 | 0.80 | 0.69 | 1.04 | **0.47** | 1.84-3.60 | 1.78 |
| A4_vinyl | 108 | 17.7 | 0.99 | 0.85 | 0.93 | 0.57 | 2.23-4.05 | 1.88 |
| A5_phosphazene_nBu | 133 | 15.1 | **0.41** | **0.42** | 1.63 | **0.34** | 0.94-2.51 | 1.57 |
| A6_phosphinoborane | 136 | 17.5 | 0.93 | 0.80 | 0.96 | 0.53 | 2.10-3.91 | 1.85 |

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
| tet_aminoborane.partial | -56.0 | -66.0 | -67.6 | -65.5 | - | - | - | - |
| tet_mixPA_BN_one.partial | - | - | - | - | - | - | - | - |
| tet_phosphazene.partial | -43.4 | -49.4 | - | - | - | - | - | - |
| tet_phosphoramidate.partial | -60.7 | -68.7 | -69.2 | -70.9 | - | - | - | - |
| tet_thiazyl_phos.partial | - | - | - | - | - | - | - | - |

## Explicit-solvent GFN-FF MD (8-mer, 400 ps, droplet in a soft spherical wall; stats over last 300 ps)
| backbone | seq | solvent | T | seeds | Rg A (sd) | Rg start->end | nonlocal contacts | solvent CN/heavy atom | frac heavy atoms w/o solvent | COM offset/R | max bond A |
|---|---|---|---|---|---|---|---|---|---|---|---|
| aminoborane | aaaaaaaa | C2H6 | 184 | 1 | 4.3 (0.1) | 4.1->4.2 | 13.3 | 4.0 | 0.05 | 0.15 | 1.71 |
| aminoborane | apbsapbs | C2H6 | 184 | 1 | 4.4 (0.3) | 4.8->4.2 | 10.9 | 4.4 | 0.04 | 0.17 | 1.86 |
| phosphoramidate | aaaaaaaa | C2H6 | 184 | 1 | 4.7 (0.1) | 4.9->4.6 | 30.8 | 3.7 | 0.07 | 0.14 | 1.96 |
| phosphoramidate | apbsapbs | C2H6 | 184 | 1 | 5.1 (0.2) | 5.1->4.8 | 26.7 | 4.2 | 0.06 | 0.12 | 1.97 |
| aminoborane | aaaaaaaa | CH4 | 111 | 1 | 4.3 (0.1) | 4.3->4.3 | 12.6 | 3.5 | 0.03 | 0.11 | 1.66 |
| aminoborane | apbsapbs | CH4 | 111 | 1 | 4.8 (0.1) | 4.7->4.8 | 6.8 | 3.9 | 0.01 | 0.08 | 1.85 |
| phosphoramidate | aaaaaaaa | CH4 | 111 | 1 | 5.0 (0.3) | 5.5->4.9 | 27.5 | 3.3 | 0.03 | 0.10 | 1.94 |
| phosphoramidate | apbsapbs | CH4 | 111 | 1 | 5.7 (0.1) | 5.8->5.8 | 12.7 | 3.7 | 0.03 | 0.07 | 1.93 |
| aminoborane | aaaaaaaa | CO2 | 250 | 1 | 4.4 (0.2) | 4.6->4.4 | 9.2 | 14.8 | 0.00 | 0.11 | 1.71 |
| aminoborane | apbsapbs | CO2 | 250 | 1 | 4.4 (0.4) | 4.6->3.9 | 9.7 | 15.3 | 0.00 | 0.12 | 1.89 |
| phosphoramidate | aaaaaaaa | CO2 | 250 | 1 | 6.4 (0.1) | 6.5->6.4 | 1.2 | 16.5 | 0.00 | 0.08 | 1.97 |
| aminoborane | aaaaaaaa | LiKNO3 | 420 | 1 | 4.4 (0.1) | 4.7->4.5 | 10.0 | 23.1 | 0.00 | 0.06 | 1.80 |
| phosphoramidate | aaaaaaaa | LiKNO3 | 420 | 1 | 5.2 (0.1) | 5.2->5.1 | 15.5 | 17.1 | 0.00 | 0.09 | 2.05 |
| phosphoramidate | apbsapbs | LiKNO3 | 420 | 1 | 5.8 (0.2) | 5.7->5.9 | 3.2 | 17.6 | 0.00 | 0.04 | 2.07 |
| aminoborane | aaaaaaaa | N2 | 77 | 1 | 4.4 (0.1) | 4.3->4.5 | 9.4 | 16.3 | 0.00 | 0.05 | 1.69 |
| aminoborane | apbsapbs | N2 | 77 | 1 | 4.7 (0.1) | 4.7->4.6 | 6.7 | 16.9 | 0.00 | 0.06 | 1.86 |
| phosphoramidate | aaaaaaaa | N2 | 77 | 1 | 6.2 (0.1) | 6.3->6.1 | 3.7 | 15.6 | 0.00 | 0.04 | 1.96 |
| phosphoramidate | apbsapbs | N2 | 77 | 1 | 6.1 (0.1) | 6.2->5.9 | 0.2 | 17.7 | 0.00 | 0.03 | 1.94 |
| aminoborane | aaaaaaaa | NH3 | 240 | 1 | 3.9 (0.1) | 3.9->3.9 | 21.4 | 2.5 | 0.31 | 0.47 | 1.73 |
| aminoborane | apbsapbs | NH3 | 240 | 1 | 5.0 (0.1) | 5.2->5.0 | 5.6 | 6.1 | 0.01 | 0.04 | 1.89 |
| phosphoramidate | aaaaaaaa | NH3 | 240 | 1 | 5.9 (0.1) | 5.9->6.0 | 6.6 | 4.9 | 0.05 | 0.08 | 1.98 |
| phosphoramidate | apbsapbs | NH3 | 240 | 1 | 5.4 (0.1) | 5.3->5.4 | 24.8 | 5.5 | 0.04 | 0.10 | 1.99 |
| aminoborane | aaaaaaaa | S8 | 400 | 1 | 4.4 (0.2) | 4.1->4.6 | 10.5 | 11.5 | 0.00 | 0.08 | 1.77 |
| aminoborane | apbsapbs | S8 | 400 | 1 | 4.3 (0.2) | 4.2->4.6 | 12.0 | 11.5 | 0.00 | 0.09 | 1.94 |
| phosphoramidate | aaaaaaaa | S8 | 400 | 1 | 7.1 (0.1) | 6.8->6.9 | 0.2 | 8.6 | 0.00 | 0.08 | 2.03 |
| phosphoramidate | apbsapbs | S8 | 400 | 1 | 6.5 (0.1) | 6.4->6.5 | 2.1 | 9.5 | 0.01 | 0.11 | 2.05 |

## Density (Bains criterion) and sedimentation Peclet number for a 1 um cell (r = 0.5 um)
Pe = (4pi/3) * drho * g * r^4 / kT (viscosity cancels); cell = 30 vol% nova 4-mer polymer in the solvent.
Polymer density from calibrated V_m of the 4-mers: 1.13, 0.89, 1.02, 1.12, 0.97 g/cm3 (mean 1.02)
| solvent | rho solvent | rho polymer / rho solvent | Pe Earth (g 9.81) | Pe Titan (g 1.35) |
|---|---|---|---|---|
| N2 77K | 0.81 | 1.27 | 0.16 | 0.02 |
| CH4 94K | 0.45 | 2.29 | 0.34 | 0.05 |
| CH4 111K | 0.42 | 2.42 | 0.30 | 0.04 |
| C2H6 94K | 0.65 | 1.58 | 0.22 | 0.03 |
| C2H6 184K | 0.54 | 1.88 | 0.15 | 0.02 |
| CO2 220K | 1.17 | 0.88 | -0.04 | -0.00 |
| CO2 250K | 1.05 | 0.98 | -0.00 | -0.00 |
| CO2 280K | 0.88 | 1.16 | 0.03 | 0.00 |
| NH3 240K | 0.68 | 1.50 | 0.08 | 0.01 |
| S8 400K | 1.79 | 0.57 | -0.11 | -0.01 |
| LiKNO3 420K | 1.90 | 0.54 | -0.12 | -0.02 |
