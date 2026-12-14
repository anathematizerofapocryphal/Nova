
## g4h9 network (4 generations, <=9 heavy atoms) — 47 autocatalytic cores
- All amidine/guanidine-carried. Guanidine in 36/47, formamidine in 32/47, 3-iminopropionitrile in 17.
- Thermo (DFT, NH3 240 K; g4h9/cores_thermo.json): every step downhill in 3 cores; max step <= +15 kJ/mol in 11; <= +30 in 15.
  Best: core 4 (3-iminopropionitrile / formamidine, max step -9), cores 5 and 8 (cyanoguanidine/biguanide-type, max -1).
- The flux-weighted totals in the file are meaningless for cores whose MILP flux was unbounded (values ~ -13000); use per-step dG.

## DFT barriers (B3LYP-D3BJ/def2-SVP + PCM(NH3) TS; 240 K, NH3 as pure liquid)
| reaction | dG_act kJ/mol | imag freq | t1/2 at 240 K |
|---|---|---|---|
| NH3 + HCN -> formamidine (NH3 relay) | 129 | 1079i | ~4e7 yr |
| NH3 + cyanamide -> guanidine (NH3 relay) | 132 | 1151i | ~1e8 yr |
Uncatalysed background is very slow, so amidine-carried steps need dG_act below ~120 to dominate.
| formamidine + HCN -> N-formimidoylformamidine (NH3 relay) | 139 | 345i + 92i (2nd mode soft, likely grid noise) | ~2e10 yr |
Reading: the amidine-carried addition is ~10 kJ/mol SLOWER than the direct NH3 addition at equal 1 M (NH3 already
counted as 40 M liquid). With formamidine at 0.01-0.1 M the carried route is a further 5-9 kJ/mol behind, so the
neutral formamidine cycle is swamped by the background by a factor of ~10^3-10^4. TS character differs: 345i (C-N
formation, protons lagging -> stepwise/zwitterionic) vs 1079i (concerted proton relay) for NH3.
Next: cationic relays (general acid catalysis). NH4+ is the solvated proton in NH3 and HCN is partly ionised there
(NH4+ CN- pairs), so [NH4+] ~ [HCN] is plausible. Amidinium relay = product catalysis (autocatalysis by catalysis,
not by stoichiometric incorporation): NH3+HCN_formamidinium, NH3+cyanamide_guanidinium.
| NH3 + cyanoacetylene -> 3-aminoacrylonitrile (NH3 relay, concerted C-protonation) | 169 | not fully converged (80 steps) | — |
REJECTED as a mechanism artefact: experimentally cyanoacetylene + NH3 is fast in water (Ferris, Sanchez & Orgel 1968,
minutes-hours at room temperature). The model forced a concerted 6-ring relay that puts the proton on carbon, which has
a large intrinsic barrier; the real path is stepwise (N attack -> zwitterion / allenyl-ketenimine anion, then
protonation). formamidine+cyanoacetylene_shuttle (same flaw) was stopped. Queued NH3+cyanoacetylene_NH4 (NH4+ delivers
the proton) as a better model; a zwitterion-intermediate scan is the proper fix.

## Catalysed (relay) barriers — 9 Dec, 14:30 UTC
- NH3+HCN_NH4 gave 176 kJ/mol. **Rejected as a mechanism artefact.** The TS geometry shows the C-N bond already formed (1.47 A),
  the nucleophile's own H doing a strained 4-centre transfer to the nitrile N (N-H 1.29/1.44 A), and NH4+ separately
  half-protonating the same N (1.17/1.47 A). Three imaginary modes (1814i, 131i, 12i). The product template asked
  NH4+ to *accept* the nucleophile's proton, which an ammonium cannot do, so xTB relaxed into this hybrid.
  The same flaw applies to every cationic relay (NH4+, formamidinium, guanidinium), so those jobs were cancelled.
- Physical reasoning (no calculation needed): nitrile pKaH is about -10 (water scale) and NH4+ is about 9. Even partial
  proton transfer from NH4+ to a nitrile N buys little, so general-acid catalysis of NH3 + RCN should be weak.
  The useful catalyst should be **bifunctional** (accepts the N-H proton and gives one to the nitrile N in the same step).
- Added shuttle 5 = neutral formamidine (8-membered relay; C=N shifts across the amidine). Jobs NH3+HCN_amidine,
  NH3+cyanamide_amidine. Formamidine is itself a core product, so a positive result means **autocatalysis**.
- Caveat to resolve: in liquid NH3, HCN (pKa 9.2 in water) should be largely ionised or ion-paired as NH4+CN-.
  The neutral-HCN barriers then apply only to the neutral fraction, and CN- + HCN (the classic oligomerisation start)
  competes. Not yet computed; anionic PCM energies in NH3 would need explicit solvation to be trusted.
- NH3+HCN_amidine (bifunctional formamidine relay): 139 kJ/mol, but the DFT TS search hit maxsteps = 80 without
  converging (initial Hessian had 7 imaginary modes). Not reliable. Continuation running (ts_continue.py, 150 steps;
  the old result is kept as ts/NH3+HCN_amidine.unconverged1.json once the new one lands).
  Even at face value, formamidine at 1 M (139) loses to solvent NH3 at pure-liquid activity (129):
  no autocatalytic advantage unless the converged TS drops by > ~15 kJ/mol.
- Check the other ts_opt logs for "Maximum iterations reached": any such barrier is provisional.
- formamidine+cyanamide_shuttle (NH3 relay): 148 kJ/mol, converged (383i + soft 100i). t1/2 ~ 2e5 yr at 300 K,
  ~1e12 yr at 240 K: a slow step; biguanide-type cores need catalysis even in warm NH3.
- NH3+HCN_amidine CONVERGED (ts_continue, 1058i + soft 46i): 137 kJ/mol vs 129 for the solvent-NH3 relay.
  Formamidine at 1 M is no better a proton relay than solvent NH3 (~40 M): **no autocatalysis by the core product**.
  The amidine network needs an external catalyst (surface/metal) or heat.
- aminoacrylonitrile_imine+NH3_shuttle: 151 kJ/mol (1 M, 240 K). Slower than the HCN+NH3 relay (129); not a shortcut.
