# ws9 sulfur summary (auto-generated)

| reaction | GFN2 400 K | DFT 400 K | GFN2 500 K | DFT 500 K |
|---|---|---|---|---|
| PMe3 -> Me3P=S | -57.0 | -101.1 | -56.0 | -99.6 |
| P(OMe)3 -> (MeO)3P=S | -11.7 | -105.5 | -8.5 | -101.8 |
| P(NMe2)3 -> (Me2N)3P=S | -67.3 | -112.2 | -65.4 | -109.8 |
| H3B.NMe3 B-H -> B-SH | -27.2 | -68.8 | -27.2 | -68.3 |
| H2B=NMe2 B-H -> B-SH | -17.8 | -76.0 | -18.1 | -75.8 |
| 2 Me2NH -> Me2NSNMe2 + H2S | 46.2 | 96.6 | 48.7 | 100.0 |
| 2 Me2NH -> Me2NSSNMe2 + H2S | 43.6 | 98.5 | 47.7 | 104.1 |
| MeSSMe -> MeSSSMe | -4.1 | -0.5 | -3.0 | 1.1 |
| MeSSSMe -> MeSSSSMe | -2.0 | 0.5 | -1.5 | 1.5 |
| Me3N -> Me3N+-S- (amine S-adduct) | 118.3 | 93.2 | 120.3 | 95.7 |
| Me2S -> Me2S=S | 57.8 | 50.2 | 58.5 | 51.4 |
| MeSCN -> MeSSCN | 11.9 | 19.6 | 12.6 | 20.8 |
| 2 Me3P=NMe -> 2 Me3P=S + MeN=S=NMe | 54.6 | -40.8 | 49.3 | -48.4 |
| P-N link: Me2P(O)NMe2 -> Me2P(O)-S-NMe2 | 61.0 | 69.2 | 61.7 | 70.4 |
| N-H: 2 Me2P(O)NHMe -> [..NMe]2S + H2S | 59.0 | 104.4 | 65.3 | 111.7 |
| homolysis MeS-SMe | 226.4 | 210.8 | 217.6 | 198.1 |
| homolysis MeSS-SSMe | 118.4 | 69.8 | 106.4 | 53.9 |
| homolysis MeSSS-SSSMe | 113.9 | 89.4 | 101.1 | 72.8 |
| S8 ring opening (triplet chain) | 144.5 | 122.9 | 140.8 | 119.1 |
| homolysis Me2P(S)-SMe | 219.2 | 223.1 | 207.4 | 207.4 |
| homolysis Me2B-SMe | 390.2 | 371.0 | 378.7 | 355.7 |
| Me3N + S8 -> Me3N+-S8- (zwitterion) | 122.5 |  | 131.9 |  |
| Me2NH + S8 -> Me2N-S8-H (neutral) | 31.4 |  | 41.2 |  |
| 2 Me2NH + S8 -> [Me2NH2+][Me2N-S8-] | 149.6 |  | 170.7 |  |
| 3 Me2NH + S8 -> Me2NH.[Me2NH2+][Me2N-S8-] | 225.5 |  | 263.5 |  |
| 2 MeNH2 + S8 -> [MeNH3+][MeNH-S8-] | 250.9 |  | 271.2 |  |

# delta of S-rich backbones (C5 coh protocol, proportional fit kp=1.082, Vm=1.784 V_vdW)

S8 400 K: delta 25.6, V 143.3 cm3/mol. Polar backbones read 1.5-2 MPa^0.5 low with this fit (C5 polymer check).

| 4-mer | E_coh GFN-FF | delta fit | delta +1.5 (bias-corrected) | chi S8 l12=0 | chi l12=0.02 | frames rejected |
|---|---|---|---|---|---|---|
| poly_PDMS | 73 | 15.2 | 15.2 | 4.64 | 5.31 | 0 |
| poly_PE | 38 | 14.6 | 14.6 | 5.16 | 5.80 | 0 |
| poly_PMMA | 123 | 17.6 | 17.6 | 2.74 | 3.51 | 0 |
| poly_nylon6 | 215 | 20.2 | 20.2 | 1.25 | 2.14 | 0 |
| srx_S1_disulfide | 180 | 18.5 | 20.0 | 1.35 | 2.23 | 0 |
| srx_S2_tetrasulfide | 244 | 19.1 | 20.6 | 1.07 | 1.98 | 0 |
| srx_S3_thiophosphonate | 173 | 17.6 | 19.1 | 1.78 | 2.62 | 0 |
| srx_S4_thioborane | 144 | 17.9 | 19.4 | 1.65 | 2.50 | 0 |
| srx_S5_thiazyl | 137 | 17.7 | 19.2 | 1.73 | 2.58 | 0 |
| tet_aminoborane | 135 | 18.9 | 20.4 | 1.17 | 2.06 | 0 |
| tet_phosphazene | 172 | 19.6 | 21.1 | 0.87 | 1.80 | 0 |
| tet_phosphoramidate | 295 | 24.1 | 25.6 | 0.00 | 1.13 | 0 |
| tet_thiazyl_phos | 231 | 18.6 | 20.1 | 1.28 | 2.17 | 0 |

Long chains dissolve if chi < 0.5. poly_* rows are C5's validation polymers (no bias correction).

