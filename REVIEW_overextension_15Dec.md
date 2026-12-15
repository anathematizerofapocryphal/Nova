# Over-extension review, 15 Dec 2026 (container 0)

Question asked: is any method being used outside the range it was fitted or validated on? Items are ordered by how
much a conclusion depends on them. Items already handled are marked FIXED.

## Serious (a conclusion currently rests on it)
1. **Backbone cohesion fit (C5)**: FIXED / in progress. Small-liquid fit applied to 4-mers 3-6x beyond its range.
   C5 is validating on PE, PDMS, PMMA and nylon-6.
2. **SMD at cryogenic T and in molten S8 (C5 and C0's letter screen).**
   - SMD's atomic surface-tension (CDS) coefficients were fitted to 298 K solvation data in organic solvents. C5
     feeds working-T descriptors (N2 at 77 K, CH4 at 111 K, S8 at 400 K), but the coefficients are not T-dependent,
     so the non-electrostatic part at 77-111 K is an extrapolation of about 200 K.
   - S8 (n 1.87, gamma 86 cal/mol/A2) lies outside SMD's training set: CS2 is n 1.63 and diiodomethane n 1.74.
   - Consequence: absolute SMD values in N2, CH4 and S8 are unreliable. Differences between similar letters cancel
     much of the error, so C0's letter spreads are less affected, but the "S8 best letter set, 0.2 RT" and "N2 worst"
     results are not trustworthy.
   - Fix: treat N2/CH4/S8 SMD as qualitative. For 2-3 letters, check one solvent with explicit GFN-FF MD
     (thermodynamic integration or a cluster binding-energy proxy).
3. **Solvent-exchange rates (C3, translation/processive.py).**
   - Water k_ex (Helm & Merbach) is Arrhenius-scaled to NH3, H2S, SO2 and HF. Cu(I) is assumed (1e8).
   - Mechanisms change with the solvent: in NH3 the exchange of Mg2+, Zn2+ and Al3+ is not the water value.
   - C3 states ±2 orders of magnitude, but reader speed and error are computed from these and fed into cell models.
   - Fix: present speeds only as ranges and never rank metals on speed alone. Where measured NH3 or MeCN exchange
     rates exist (Ni2+, Co2+ in NH3: Merbach group), use them as anchors.
4. **Aqueous pK calibration moved into non-aqueous phases (C4 acidswitch; C2 prot2).**
   - Hammett bases (nitrobenzene, dinitroaniline) are a sound anchor for H2SO4/HF.
   - The H2S calibration uses aqueous pKa of pyridine, aniline and imidazole in a solvent of eps 9 at 200 K. There,
     ion pairing dominates and aqueous pKa is not transferable.
   - Fix: report H2S switch results only relative to a reference base (the relative scheme), with no absolute pK.
     C2's relative scheme in H2SO4 is the right design.

## Moderate (caveated, but worth tightening)
5. **ALPB/PCM stand-ins at 298 K for cold solvents (C1, C2, C3).** GFN-FF with ALPB(CH2Cl2) for H2S and ALPB(water)
   for HF. Boltzmann weights at 240 K are taken from 298 K-parameterised implicit solvation and GFN-FF electronic
   energies with no conformational entropy (C1). C1 states that the fold signal means "possible in principle"; keep
   it that way.
6. **Ideal solid solubility far below Tm (C0's own l12 fit; C5's Walden-rule activity at Tm = 350 K).**
   - ln a = -dHfus/R (1/T - 1/Tm) without dCp, used 185-260 K below Tm for naphthalene and biphenyl. That is why
     naphthalene gave a negative l12.
   - The benzene point (185 K below Tm, best data) is the one to trust: l12 0.037.
   - C5 sets every solute's Tm at 350 K, which is arbitrary.
   - Fix: weight benzene, and show the crystalline-solute column as illustrative only.
7. **Short GFN2 reactive MD (C5 rx, C0 melt screen).** 10 ps (C5) or 6 ps (C0) at 400-500 K sees only barriers
   below about 60-70 kJ/mol. "No reaction" is not stability over a generation (C0's copy-cycle model needs at least
   103 kJ/mol in NH3). Report it as "no fast reaction".
8. **GFN2 geometries for open-shell/redox metals (C3)**: FIXED for Cu(II)-S (cu2fix). Fe(II)/HS- still uses GFN2 and
   should get the same DFT re-optimisation before its numbers are used.

## Minor
9. B3LYP barriers (C0) err low by 10-20 kJ/mol, which is conservative for stability claims.
10. C2's Pvap of H2SO4 (1e-9 bar, ±6 kJ/mol) is flagged and does not change any verdict.
11. Regular-solution theory for NH3 (C5) is flagged in the table. It should simply not be shown for NH3.
