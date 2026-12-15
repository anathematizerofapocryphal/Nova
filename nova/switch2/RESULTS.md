# WS4 (switch2): acid switch in acid side-phases, and energy currency in NH3. Status: RUNNING (14 Dec)

Numbers are filled in from `acidswitch.json`, `energy.json` and `carbamate.json` (`python <script>.py report`).
Nothing below is final until the calibration section is filled in.

## Methods
- `acidswitch.py`: cluster-continuum, as in inorganic/protonation.py. Each solute has 3 explicit solvent molecules;
  the lyonium ion (H3S+, H2F+, H3SO4+, NH4+) also has 3. GFN2 geometry (best of 3 starts), RRHO at the phase T,
  then M06-2X/def2-TZVP + IEF-PCM (SVP) at the phase eps. Phases: H2S (200 K, eps 9.3), HF (273 K, eps 84),
  H2SO4 (298 K, eps 100), NH3 (240 K, eps 22.4). Metal complexes: Cu(I) with CN 2 and Mg(II) with CN 6; the other
  ligands are solvent molecules.
- `energy.py`: link-forming steps from activated monomers, using the linkchem pipeline (B3LYP-D3BJ/TZVP + PCM NH3,
  240 K, 1 M). The Cu(II)->Cu(I) coupled steps use the readout method plus cluster-continuum NH4+.
- `carbamate.py`: CO2 + N-H letter -> carbamic acid or carbamate, in liquid CO2 (eps 1.6) and in NH3.

## Fixes applied from REVIEW_14Dec.md (container 4 section), 14 Dec ~17:15 UTC
1. **Leaving groups that are acids in NH3.** IM4 (HF), PP1 (phosphonic acid), PP4 (AcOH), SS3/SN1 (sulfinic acid),
   SS1 (2-thiopyridone) and SS2 (persulfide) now get a correction for deprotonation by NH3:
   dG += -RT ln(1 + exp(-dG_dep/RT)). dG_dep is HA(NH3)3 + (NH3)4 -> A-(NH3)3 + NH4+(NH3)3, computed by
   cluster-continuum (acidswitch.py, phase NH3). Caveat: this mixes M06-2X (correction) with B3LYP (step), and
   ignores ion pairing.
2. **Lyonium at 1 M; calibration.** Raw "lyonium at 1 M" dG values are no longer used.
   - Each phase gets calibration bases with known aqueous-scale pKBH+ (Hammett framework), in the same 3-molecule shell:
     H2SO4 and HF use nitrobenzene (-11.38), 2,4-dinitroaniline (-4.53), acetic acid O-protonation (-6.1) and
     imidazole (6.95); H2S uses pyridine (5.23), aniline (4.60) and imidazole (6.95).
   - Fit dG_calc = -RT ln10 pK + c. **If the residuals exceed 15 kJ/mol or are not constant, the scheme fails**, and
     only the relative scheme (BH+ + Ref -> B + RefH+) is reported.
   - Letter and release pK values are given relative to the fitted bases (the relative scheme), and dG in the neat
     medium uses its acidity function: H0 = -11.9 for 100 % H2SO4 and -15.1 for anhydrous HF. This replaces the
     1 M lyonium assumption.
   - **Neat H2S has essentially no protonating agent** (its autoprotolysis is negligible). An H2S side-phase can
     switch only if an acid is added; the result is the H0 such an acid would need to reach.
3. **Chemistry caveats.** These are computed anyway but flagged:
   - In HF, Mg precipitates as MgF2.
   - Cu(I) does not survive in H2SO4.
   - Thiols and thiolates are oxidised by conc. H2SO4.
   - Any H2SO4 entry involving Cu or S letters is formal only.
4. **Carbamate.** In liquid CO2 the 2:1 ammonium carbamate precipitates as a solid salt. Its lattice energy makes the
   real reaction much more downhill than the eps-1.6 ion pair (C2) suggests. Any amine-bearing monomer in liquid CO2
   will probably precipitate.

## Over-extension review (15 Dec), applied
- **H2S:** aqueous pKa values do not transfer to eps 9.3 at 200 K, where ion pairing dominates. So H2S results are
  reported only in the relative scheme, against imidazolium/imidazole in the same shell: L + imidH+ -> HL + imidazole,
  and release by imidH+. There is no absolute pK or H0 for H2S. Small fit residuals there would not validate anything.
- **Energy steps:** the leaving-group deprotonation correction (dG_dep) mixes M06-2X with B3LYP and ignores ion pairing
  in NH3 (eps 22). It carries about ±10 kJ/mol, so wherever it decides a ranking, that ranking is uncertain.

## Early observation (raw, not yet calibrated)
- During GFN2 optimisation in HF, the acetate, MeS-, HS- and imidazole clusters took a proton from the solvent shell.
  The same happened for acetate in H2SO4. These letters are levelled, i.e. fully protonated, in those phases.
- So the free-letter "dG" values for those entries describe a different species and are not equilibrium numbers.
  The flag `proton_moved_in_cluster` in `acidswitch.json` lists them.
- Consequence for the nova cell: in neat HF or H2SO4, carboxylate, thiolate and imidazole letters are always
  protonated. Any switch there would have to work by protonating the metal-bound letter, which is what the release
  dG and pK entries test.

## Pending
- Calibration fit
- Phase x letter pK table
- Release dG at neat H0
- Energy-currency ranking (DFT queued after acidswitch)
- ts_opt barriers for the 2 best currencies
- Carbamate table
