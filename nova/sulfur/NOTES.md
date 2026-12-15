# ws9 Task 2 prep: S8 sulfurization reference set (pre-repo, local only)

Done while add_repo was blocked. Copy into nova/sulfur/ on ws9-sulfur once the repo is attached.

Method: GFN2-xTB 6.7.1, --ohess vtight, ALPB(CS2) used as a low-ε stand-in for liquid S8
(ε≈3.5 for S8 vs 2.6 for CS2; this is a proxy, not an S8 solvent model). RRHO thermo at T.
S transferred per 1/8 S8 (crown). Lowest MMFF conformer of 12, then xtb. All 19 species are
true minima (H2B=NMe2 first landed on a C2v methyl-rotor saddle and was restarted; sref.py now
does that automatically). S8 check: r(S–S) 2.057 Å, |τ| 98.1–98.3°, matches the crown.

| reaction (per S added)            | ΔG 400 K | ΔG 500 K |
|-----------------------------------|---------:|---------:|
| PMe3 → Me3P=S                     |   −55.6  |   −54.1  |
| P(OMe)3 → (MeO)3P=S               |   −10.3  |    −6.6  |
| P(NMe2)3 → (Me2N)3P=S             |   −65.9  |   −63.5  |
| H3B·NMe3, B–H → B–SH              |   −25.7  |   −25.2  |
| H2B=NMe2, B–H → B–SH              |   −16.3  |   −16.2  |
| 2 Me2NH → Me2N–S–NMe2 + H2S       |   +49.1  |   +52.5  |
| 2 Me2NH → Me2N–SS–NMe2 + H2S      |   +47.9  |   +53.5  |
| MeSSMe → MeSSSMe                  |    −2.6  |    −1.0  |
| MeSSSMe → MeSSSSMe                |    −0.6  |    +0.4  |
(kJ/mol)

Read-out, with caveats:
- P(III) is sulfurized in S8 at both temperatures (alkyl- and amino-phosphines especially).
  It's also known to be fast at room temperature, so the barrier is far below the 202 kJ/mol
  G_dec floor. P(III) letters are out unless they are already P(V)=S.
- The phosphite value (−10) is suspiciously small next to PMe3. It needs a DFT check before
  anyone relies on it.
- B–H → B–SH is downhill by 16–26 kJ/mol. Whether it happens depends on the barrier, which is
  not computed yet.
- Neutral N–H → N–S coupling with H2S loss is uphill by about 50 kJ/mol in a closed system.
  This does NOT cover amine-catalysed S8 ring opening (ionic, R3NH+ / Sx−), which a neutral
  gas-ish model can't see. Treat amines as unresolved, not safe.
- Polysulfide chain growth is thermoneutral (±3), so S-rich backbones will equilibrate their
  S-chain lengths with the melt. That's expected; it isn't decomposition.
- All values are thermodynamic. The copy-cycle windows are barriers, so the next step is
  TS searches for the downhill channels, followed by DFT single points.

Files: sref.py (driver), sref_400K.json, sref_500K.json, calc_*K/ (xtb outputs).
xtb lives in this session's scratchpad, not at the setup.sh path.

## Round 2 (GFN2, 04:45 UTC; DFT check running): ΔG in kJ/mol at 400 / 500 K
- S8 letter set is thermodynamically safe in S8: Me3N→Me3N⁺–S⁻ +120/+122, Me2S→Me2S=S +59/+60, MeSCN→MeSSCN +13/+15.
  The ionic amine-catalysed ring opening is still not modelled.
- Backbone links resist sulfurization: phosphazene 2 P=N → 2 P=S + MeN=S=NMe +47/+40, S into P–N +62/+64,
  N–H → N–S–N + H2S +62/+69.
- Homolysis, which estimates the radical-exchange barrier and is to be compared with G_dec ≥ 202 (400 K) / ≥ 253 (500 K):
  MeS–SMe 215/202, MeSS–SSMe 107/91, MeSSS–SSSMe 102/86, S8 ring opening 145/141, Me2P(S)–SMe 208/192, Me2B–SMe 379/363.
  The tri- and higher polysulfide links cleave about 100 kJ/mol too easily. Disulfides are borderline by themselves, but
  in S8 they pick up sulfur (MeSSMe→MeSSSMe −3) and turn into weak polysulfides. So polysulfide backbones look like
  they FAIL the decay window in S8, because sequence scrambles through S–S radical exchange. P–S is borderline;
  B–S is strong against homolysis (other B–S exchange routes are untested).
