# S8 / thiyl / polysulfide barriers (B3LYP-D3BJ/def2-TZVP+PCM(3.5)//SVP+PCM, GFN2 RRHO, 1 M), kJ/mol

Compare with the copy-cycle window: unwanted chemistry needs dG# >= G_dec (202 at 400 K, 253 at 500 K).

| reaction | TS geometry | flag | dE# TZ | dG# 400 K | dG# 500 K | SVP path max | GFN2 path max |
|---|---|---|---|---|---|---|---|
| B6_Me2NH_S8 | path_max | max_at_end | 91.7 | 161.5 | 176.8 | 128.1 | 89.1 |
| B7_Me2NH_S8_2amine | path_max | ok | -12.4 | 108.5 | 134.1 | 32.2 | 40.3 |
| B1_phosphazeneN_S8 | path_max | max_at_end | -1.2 | 64.5 | 79.3 | 32.3 | 0.0 |
| B5_MeSSrad_phosphazeneN | path_max | ok | 76.5 | 142.6 | 158.9 | 96.1 | 99.9 |
| B9_MeSSanion_phosphazeneP | path_max | max_at_end | 159.2 | 226.1 | 241.1 | 174.0 | 137.2 |
| B3_phosphoramidateN_S8 | path_max | max_at_end | 164.5 | 240.4 | 257.2 | 193.0 | 140.6 |
| B4_MeSSrad_abstracts_HN | path_max | max_at_end | 128.9 | 185.0 | 201.6 | 154.9 | 78.0 |
| B8_MeSSanion_phosphoramidateP | path_max | max_at_end | 100.5 | 167.8 | 182.8 | 120.5 | 66.2 |
| B2_PMe3_S8_ref | path_max | ok | 4.7 | 56.2 | 66.9 | 25.7 | 123.1 |

path_max = TZ energy at the DFT maximum of the lower envelope of the forward and backward GFN2 scans (upper-bound-like estimate, TS search failed or skipped).
max_at_end: energy still rising at the end of the scan (the product is uphill; dE# is a lower bound).
Pseudo-first-order in neat S8 (~7 M): subtract RT ln 7 (6.5 kJ/mol at 400 K) for the S8 reactions.
