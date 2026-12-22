# WS4 (switch2): acid switch in acid side-phases, and energy currency in NH3. Status: results in; ts_opt barriers + Mg/H2SO4 rerun RUNNING (15 Dec)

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

## 1. Calibration check (lyonium scheme), 15 Dec
Fit dG_calc = -RT ln10 pK + c over known pK_BH+ bases. Residuals (kJ/mol):
| phase | bases (pK) | residuals | verdict |
|---|---|---|---|
| HF | PhNO2 (-11.38), DNA (-4.53), AcOH (-6.1), imidazole (6.95) | +19, +5, +37, -61 | fails (>15, not constant) |
| H2SO4 | same | +105, -125, -102, +123 | fails badly |
| H2S | py (5.23), PhNH2 (4.60), imidazole (6.95) | -2, +21, -19 | fails (>15) |
The absolute lyonium scheme (LyH+(S)3 at 1 M) is not usable, so I switched to the relative scheme, as asked.
Part of the cause: the proton moved inside the cluster for every free letter in HF and H2SO4, and for AcOH/imidazole
in H2SO4 (`proton_moved_in_cluster` in acidswitch.json). Those letters are already levelled (fully protonated) in
these media, so their "free letter" dG says nothing beyond "HL dominates".

**Relative scheme used:** donor = an intact weak reference base BH+ (DNA = 2,4-dinitroaniline, PhNO2; clusters did
not proton-transfer). The real acidity of the neat medium (its real lyonium activity, via H0, not 1 M LyH+) enters as
dG = dG_rel - RT ln10 (pK_ref - H0). Two references give the spread. H2S: relative to imidH+ only (review 15 Dec).

## 2. Phase x letter table (kJ/mol)
Free letters: levelled (HL) in HF and H2SO4 by direct observation (proton transferred inside the cluster).
H2S, relative to imidH+ (L + imidH+ -> HL + imidazole): acetate -45.5, MeS- -65.9, HS- -49.6 (all protonated by
imidazolium).

Release of a metal-bound letter by protonation, [M L] + H+ -> M + HL:
| bound letter | HF, neat (H0 -15.1), via DNA / PhNO2 | H2SO4 (H0 -11.9) | H2S, by imidH+ (relative) |
|---|---|---|---|
| Cu(I)-MeS- | -60 / -74 | unreliable* | +47 |
| Cu(I)-HS- | -128 / -143 | unreliable* | -58 |
| Cu(I)-imidazole | -48 / -62 | unreliable* | +63 |
| Mg-acetate | -76 / -91 | unreliable* | +172 |
| Mg-imidazole | -79 / -94 | unreliable* | +107 |
*H2SO4: the two references disagree by 230 kJ/mol and every value is +200 to +600 kJ/mol. The method fails here
(sulfate/bisulfate chemistry inside the clusters); no conclusion for H2SO4. Mg/H2SO4 (rerun done 15 Dec): DNA vs PhNO2 again 230 apart. The M(H2SO4)6 product
failed on a full disk (Dec 14 23:42), rerun started 15 Dec ~05:40.
dG_dep-type uncertainty: about +-10 kJ/mol on the HF values (the DNA/PhNO2 spread is 15 kJ/mol and constant).

**Answer to the task-1 question (|dG| < 20 kJ/mol):** no letter switches in *neat* HF: protonation strips every
bound letter (-48 to -143). Since dG shifts by RT ln10 = 5.2 kJ/mol per H0 unit at 273 K, a fluoride-buffered HF at
H0 of about -5 to -7 brings Cu(I)-imidazole and Cu(I)-MeS- release to within +-20 kJ/mol. In H2S, imidazolium only releases
Cu-HS- (-58), and the rest needs a donor about 12-45 pK units stronger, so there is no switch with an imidazolium
buffer. H2SO4: not determinable with this method.

## 3. Energy currency in liquid NH3 (B3LYP-D3BJ/TZVP + PCM, 240 K, 1 M), dG kJ/mol
| rank | step | dG |
|---|---|---|
| in window | IM2 N-sulfonyl imidazole + MeNH2 (imidazole leaves) | **-50.4** |
| in window | CU1 Cu(II)->Cu(I) with thiol -> disulfide (per Cu) | -38 (-76.7 per 2 Cu) |
| in window | PP3 phosphoryl imidazolide + MeNH2 | **-29.5** |
| in window | SS1 pyridyl disulfide exchange | -26.4 +-10 (LG deprot. term not usable: pyS- species broke, -1198) |
| near | IM4 sulfamoyl fluoride aminolysis | -22.0 +-10 |
| near | PP4 acyl phosphonate aminolysis | -18.0 +-10 |
| too strong | IM1 O-phosphoryl imidate | -76.8 |
| too strong | CU2 Cu(II)->Cu(I) + H-phosphinate -> P-N (2 Cu) | -147.4 |
| too weak | BN1/BN3/BN4 B-N dehydrocoupling | -15.2 / -5.2 / -10.1 |
| too weak / uphill | PP1 +7.8, PP2 -12.8, IM3 +1.5, SS2 +10.6, SS3 -2.6, BN5 +49.1, BN6 +26.9, SN1 +53.6 | |
LG deprotonation correction (+-10) changes no ranking except SS1, where it could not be computed.
Kinetic stability: DFT TS for IM2 and PP3 attacked by solvent NH3 (pure liquid; one- and two-NH3 relay), running in tsopt/ with the shared
ts_opt.py (results -> tsopt/ts/*.json). The MeNH2 versions (the useful reaction, 1 M) follow. Every TS is an upper bound on the barrier.

## 4. Liquid-CO2 carbamate switch (eps 1.6, 240 K; CO2 as pure liquid), dG kJ/mol
| reaction | in CO2 | in NH3 |
|---|---|---|
| C1 MeNH2 + CO2 -> MeNHCOOH | -3.6 | -3.5 |
| C2 2 MeNH2 + CO2 -> MeNH3+.MeNHCOO- | -29.5 | -18.0 |
| C3 Me2NH + CO2 -> Me2NCOOH | -2.4 | -1.6 |
| C4 imidazole N-carboxylation | +50.7 | +61.4 |
| C5 phosphoramidate N-carboxylation | +27.5 | +33.1 |
| C6 sulfamide N-carboxylation | +41.8 | +50.8 |
| C7 MeSH S-carboxylation | +47.8 | +50.4 |
Amine -> carbamic acid (C1, C3) lies within +-5 kJ/mol: a reversible CO2 switch on amine letters. The ion pair (C2) locks it in.

## Recommendation (provisional until the barriers finish)
- Switch: amine/carbamic acid in liquid CO2 (|dG| < 5, reversible), or Cu(I)-imidazole/thiolate in fluoride-buffered HF
  (H0 about -6). Neat HF, H2S/imidazolium and H2SO4 do not give a |dG| < 20 protonation switch.
- Currency: N-sulfonyl imidazole (IM2, -50) first and phosphoryl imidazolide (PP3, -30) second, if the barriers show
  they are kinetically stable.

## Pending
- Barriers IM2, PP3 (+ NH3 and + MeNH2): no converged TS yet (22 Dec 14:55); searches continue with fresh DFT Hessians (see HANDOFF.md)
