# delta of S-rich backbones (C5 coh protocol, proportional fit kp=1.082, Vm=1.784 V_vdW)

S8 400 K: delta 25.6, V 143.3 cm3/mol. Polar backbones read 1.5-2 MPa^0.5 low with this fit (C5 polymer check).

| 4-mer | E_coh GFN-FF | delta fit | delta +1.5 (bias-corrected) | chi S8 l12=0 | chi l12=0.02 | frames rejected |
|---|---|---|---|---|---|---|
| poly_PDMS | 73 | 15.2 | 15.2 | 4.64 | 5.31 | 0 |
| poly_PE | 38 | 14.6 | 14.6 | 5.16 | 5.80 | 0 |
| poly_PMMA | 123 | 17.6 | 17.6 | 2.74 | 3.51 | 0 |
| poly_nylon6 | 215 | 20.2 | 20.2 | 1.25 | 2.14 | 0 |
| srx_P1_phosphoramidate_S8let | 264 | 21.4 | 22.9 | 0.30 | 1.31 | 0 |
| srx_P2_phosphazene_S8let | 139 | 16.4 | 17.9 | 2.56 | 3.35 | 0 |
| srx_S0_S8ring | 115 | 28.0 | 29.5 | 0.66 | 1.95 | 0 |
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
