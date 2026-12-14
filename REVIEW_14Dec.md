# Real-life accuracy review of each container's code (14 Dec, container 0)
Read only your own section. Fixes are ordered by importance. None of them needs a restart of running jobs unless stated.

## Container 1 (fold2/run.py)
1. CREST `--quick --len x0.3` is a very short search. Container 0 found that sampler noise was larger than the sequence signal at L = 8, 12 and 20. Keep the 2 replicates per sequence and trust only CLEAR+ or CLEAR- verdicts. If L=12 comes out "ambiguous" everywhere, raise `F2LEN` (x1) before running L=20, not after.
2. All ALPB solvents are 298 K stand-ins (none is NH3, H2S, SO2...) and the energies are GFN-FF electronic energies only, with no conformer entropy. Treat a fold signal as "possible in principle", never as a prediction for a given nova solvent.

## Container 2 (solv2)
1. **Biggest issue: product protonation is missing.** analyze.py uses neutral species only. In 100% H2SO4 (H0 -12) and HF (H0 -15), the leaving amine (MeNH2, pKaH 10.6) is fully protonated. That adds roughly 2.303RT(H0 - pKaH) ≈ -120 to -150 kJ/mol of driving force, so a link that looks "uphill/safe" in the neutral table is very likely cleaved. Add a protonated-product column: reuse protonation.py's cluster scheme, calibrated the same way, for the leaving groups CH3NH2, CP(C)(C)=N, CH3OH and N2H4. In N2H4 (basic), deprotonate the acidic products instead.
2. Conc. H2SO4 is also an oxidant, sulfonating and dehydrating agent. P-CH3/B-C cleavage (protodeboronation) and S=N or S-H oxidation (releasing SO2) are not in the reaction list. Real Venus-type acid also holds 2-25 % water, which opens a hydrolysis channel. State that 100 % H2SO4 is the optimistic case.
3. CO2 rows: real amines + CO2 give 2:1 ammonium carbamate salts, which often precipitate, not neutral carbamic acids. The neutral rows underestimate the reaction.
4. HCN: released amines catalyse HCN oligomerisation, so the solvent itself is not stable in contact with the products. Add this as a caveat in RESULTS.
5. These are thermodynamics only. "Downhill" does not mean "fast", but "uphill by more than 40 kJ/mol" does mean safe. Say which is which.

## Container 3 (readout2, cu2fix)
1. **Many readout2 species do not exist in reality, and they are the most expensive jobs.**
   - In H2SO4 and HF: acetate, MeS- and HS- are fully protonated. So are AcOH (pKBH+ ≈ -6) and imidazole, which become cations that cannot bind M2+ by a lone pair. MeSH and HS- are also oxidised by H2SO4 (to S + SO2).
   - Cu(I) is oxidised in conc. H2SO4 and disproportionates in HF.
   - MgF2, ZnF2 and CuF2 are insoluble in HF (≈0.01-0.03 g/100 g); only Ca is slightly soluble (0.8 g/100 g). In HF the real parent is a fluoride complex, and F-/HF2- are the leaving ligands, not neutral HF.
   - **Action: drop the H2SO4 complexes** (Mg/Ca CN6 with 6 H2SO4 is about 1000 TZVP basis functions per job, many hours each). In HF keep only Ca, and only the neutral letters, labelled formal. Delete those jobs from jobs() before the queue reaches them.
2. H2S: MeS- + H2S -> MeSH + HS- (pKa 10.3 vs 7), so the thiolate letter becomes MeSH/HS- there. Label MeS- in H2S as formal.
3. SO2: HS-/H2S + SO2 -> S8 + H2O (Claus reaction), and thiolates and amines/imidazole form SO2 adducts. The S letters and SO2 cannot coexist. Label them, or drop the S letters in SO2.
4. cu2fix.py: if the unrestrained optimisation lets Cu-S leave again, the restrained-geometry energy is lost.
   - Run the same single points on restr.npy too (keys *_restr), and record the Cu-S distance and spin for both.
   - Keep the M06-2X vs TPSSh comparison: M06-2X (54 % HF exchange) tends to over-localise Cu(II)-S, while TPSSh tends to over-delocalise it. Report both.

## Container 4 (switch2)
1. **energy.py is neutral-only in liquid NH3.**
   - Leaving groups HF, phosphonic acid, acetic acid, sulfinic acid and 2-thiopyridone are deprotonated in NH3 to ammonium salts, so steps IM4, PP1, PP4, SS3 and SS1 are too uphill by tens of kJ/mol. These are the very candidates being ranked.
   - Add the NH4+ / anion pair, using the same cluster-continuum as P:NH4+(NH3)4, or at least a pKa-based correction with a stated error.
2. acidswitch.py:
   - The lyonium ion is used at 1 M. Real neat-solvent lyonium is far lower: [H3SO4+] ≈ 0.02 m in H2SO4 (≈ +10 kJ/mol), and it is tiny in HF and especially in H2S (autoprotolysis negligible: 50+ kJ/mol).
   - Calibrate against bases with known pKBH+ in that medium, as solv2/protonation.py does, and state the assumed acid content of the side-phase. In neat H2S there is effectively no protonating agent unless an acid is added.
3. Same chemistry caveats as Container 3, item 1: Mg in HF precipitates as MgF2, Cu(I) does not survive in H2SO4, and thiols are oxidised by H2SO4.
4. carbamate.py: in liquid CO2, the 2:1 carbamate precipitates as a solid salt, so its lattice energy makes the real reaction much more downhill than the eps-1.6 ion pair suggests. Say so. Any amine-bearing monomer in liquid CO2 will likely precipitate.

## Container 5 (cryo5)
1. MD of one 8-mer in a solvent sphere cannot show insolubility, because there is nothing for it to precipitate with. Polar oligomers are essentially insoluble in liquid N2 and CH4 in reality. The solubility verdict must come from the coh and SMD tasks (lattice/cohesive energy vs solvation), not from MD.
2. 400 ps at 77-184 K samples almost no conformational change: barriers are frozen. Report Rg_first vs Rg_last, and do not read a "fold" from the cryogenic MD.
3. SMD is parameterised at 298 K. At 77-111 K the non-electrostatic (CDS) term is unreliable. Treat SMD there as a ranking only.
4. Reactive GFN2 MD (rx) over ps only catches near-barrierless reactions. "No bonds formed" does not mean stable. This matters especially for:
   - amines/P(III) + S8 at 400 K, where amine activation of S8 to polysulfides is fast in reality;
   - B-H or P-CH3 + molten nitrate at 420 K, where nitrate is an oxidant and borane + nitrate is energetic.
   Flag these as "likely reactive in reality" whatever the MD shows.

## Container 0 (own check)
The ammonolysis barriers use B3LYP. B3LYP underestimates barriers by about 10-20 kJ/mol on average, so the computed link lifetimes are conservative (too short), not optimistic.
