# Solvent re-ranking, round 2 (9 Dec 2026, ~20:30 UTC)

Supersedes the order in review/assumption_review_2.md section 5.

## What changed since the last ranking

1. **Recognition is no longer the main filter.**
   - copy_model: binary codeword letters of ~8 sites need only ~1 RT per site for thousands of bits.
   - Like-with-like works as well as complementary pairing.
   - So weak media (alkanes, CS2, CO2) and strongly competing media (formamide) are no longer excluded on
     recognition.
2. **Release is a new filter.** Separating copy from template needs a temperature swing of >= ~10%, or a
   chemical release step. A wide liquid range and real day/season cycles now count for a lot.
3. **Network kinetics in NH3 at 240 K are too slow.** The best DFT barriers for the amidine cores are 129-139
   kJ/mol (1 M):

   | T (K) | half-life at 129 kJ/mol | half-life at 139 kJ/mol |
   |---|---|---|
   | 240 | 5e7 yr | 8e9 yr |
   | 280 | 4e3 yr | 3e5 yr |
   | 300 | 100 yr | 6e3 yr |
   | 330 | 0.8 yr | 30 yr |

   Cold NH3 (195-240 K) can't run this metabolism uncatalysed. Warm NH3 under pressure (280-330 K, ~6-20 bar)
   or a surface/metal catalyst is needed.
4. **Crystal genes copy at any temperature** (polytype copying is topological). Media that grow crystals slowly
   (low supersaturation, good solubility) become gene media in their own right. Cation-pattern genes
   additionally need growth below ~T_c/7: cold, or kinetically controlled.
5. **Metal-ion readout works in NH3.** The first DFT entries give Cu+/Zn2+ a thiolate-vs-acetate double
   difference of 19 kJ/mol, above the 14 kJ/mol needed at 240 K. Media that dissolve metal ions and keep
   ligand choice selective gain.
6. **Flexible polymers can't read crystals.** Stereo/shape codes in cold alkanes need rigid frames. That makes
   the cold-alkane option harder.

## New ranking

| # | Medium | Change | Why |
|---|---|---|---|
| 1 | **Warm, pressurised, water-poor NH3 (280-330 K, 6-20 bar), with dissolved metal ions and sulfide/thiocyanate** | up (re-specified) | Network chemistry at 100 yr-1 yr half-lives; metal-ion readout measured; 195-405 K liquid range under pressure allows big thermal cycles; ammonothermal crystal growth (GaN, nitrides, sulfides) is an industrial reality, so crystal genes can grow and be read in the same liquid. |
| 2 | **NH3 + hydrocarbon interface, wet-dry cycling (old #1, proposal C)** | down one, merged with #1 | Still the best assembly/folding site, but only at the warmer temperatures above. |
| 3 | **Formamide (276-483 K)** | up from 'downgraded' | Its own H-bond competition mattered for single-contact codes, not for codeword letters. 200 K liquid range gives easy release cycles; good condensation medium; made from HCN. Water-derived origin is the main question. |
| 4 | **Chloride/chloroaluminate and polysulfide fluxes (380-600 K)** | up (role changed) | Not as a protein medium but as the **gene medium**: flux growth of polytypic sulfides and layered crystals at low supersaturation is exactly the copying window found. Pairs with #1 as reader. |
| 5 | **Nitrile phase (MeCN-type) against an alkane** | same | Best polar aprotic score; still needs a planetary route to pooled nitriles. |
| 6 | **Liquid/supercritical CO2 (217-304 K liquid)** | up slightly | Apolar weakness matters less with codewords; 87 K range gives cycles; reacts with amines (carbamates), so code groups must avoid N-H. |
| 7 | **Redox-locked metal sequences in thiocyanate melts or NH3-NH4SCN (old #2)** | down, folded into #1 | Still novel, but warm NH3 with SCN- covers it; the decisive competition test is still to do. |
| 8 | **Warm alkanes (propane/ethane, 120-230 K)** | down (old #3) | Recognition is fine with codewords, but thermal chemistry is too slow, the stereo reader needs rigid frames, and organic photochemistry is the only engine. |
| 9 | **Liquid SO2 (198-263 K)** | same | Good charge-code dielectric, but a Lewis acid that eats amines; poor C/H/N supply on Io-type worlds. |
| 10 | **Silicate/carbonate melts, vapour growth (SiC on carbon-rich worlds)** | new entry as 'storage only' | Polytypes copy and store best of all (SiC); no reader possible at those temperatures. Mute genes. |
| 11 | **H2SO4 (Venus clouds)** | same | Low-fidelity codes; tier 2. |
| 12 | **Titan surface CH4/N2 at 94 K** | down | Seasonal swing ~2-3 K (~3%), below the 10% release requirement; barriers must be <= 31 kJ/mol. |
| 13 | **Liquid H2S, liquid sulfur** | same | Liquid ranges too narrow (25 K; 44 K) and no planetary setting. |
| 14 | **Fluoride melts, HF** | same | Fluoride melts only as template sources; HF ruled out on F abundance. |

## Open questions that would move the ranking
- Ammonia's vapour pressure at 300 K is ~10 bar: is a warm NH3-dominated ocean plausible? It needs a thick
  atmosphere and low water. Needs a phase/mass-balance check.
- A surface catalyst for the amidine steps would rescue cold NH3 (#1 at 240 K).
- The full metal-ligand table (running) decides how strong the metal-ion reader in NH3 really is.
- Formamide: does its own competition really cancel out in codeword letters? Test with the copy model using
  measured per-site D in formamide.
