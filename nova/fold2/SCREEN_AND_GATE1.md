# Paper screen + pre-set gate-1 rules (container 8, 22 Dec 15:00). Written before any gate-1 run.

## 1. Budget table (12-mers; screen8.py, screen8.json)
Bill = backbone entropy only: 4.5-9.1 J/mol/K per 3-fold rotor (R ln3 = 9.1), 12-18 per mPE ring link, times N and T.
Pay = V*(d_group - d_solvent)^2 with EVERY side group fully buried (optimistic: a 12-mer buries maybe half). Median over the
8 screen sequences. Ratio = median pay / LOW end of the bill, so it is a best case. kJ/mol.

| family | rotors per unit | MeCN 298 K: bill, pay, ratio | NH3 240 K: bill, pay, ratio | CH4 111 K ratio | N2 77 K ratio |
|---|---|---|---|---|---|
| mPE (control) | 1 ring link | 39-59, 20, **0.51** (folds in experiment) | 32-48, 91, 2.9 | 2.7 | 7.0 |
| peptide | 2 | 32-65, 27, 0.83 | 26-52, 66, 2.6 | 4.9 | 9.8 |
| aminoborane | 2 | 32-65, 27, 0.83 | 26-52, 59, 2.3 | 5.1 | 10.0 |
| mixPA_BN_one | 2.25 | 36-73, 19, 0.54 | 29-59, 45, 1.5 | 5.0 | 9.9 |
| phosphoramidate | 4 | 64-130, 30, 0.47 | 52-105, 76, 1.5 | 2.0 | 4.1 |
| thiazyl_phos | 4 | 64-130, 27, 0.41 | 52-105, 63, 1.2 | 2.4 | 4.8 |
mPE in chloroform: ratio 0.03 (unfolded in experiment). Weak spots: Fedors, acetonitrile and chloroform values are from memory;
Hildebrand is poor for polar and H-bonding liquids; side-chain entropy and counter-charges are ignored.

## 2. What it says
- It ranks the control's solvents correctly (MeCN 0.51, chloroform 0.03), but it does not show that mPE folds in MeCN. So a
  burial-only budget can't kill a chain that has strong specific contacts (stacking, metal, dative) at ratios near 0.5.
- A chain with NO such contacts needs a ratio of about 2 or more at full burial (half buried, bill just covered).
- **thiazyl_phos: moved from first to LAST, not ruled out.** (First version said DROP; softened 15:02.) Worst or near-worst ratio in MeCN
  and NH3, no NH in the backbone to make its own bonds, 4 rotors per unit. In NH3 even full burial (63) only just covers the low
  end of its bill (52-105). But the screen is rough and mPE folds at 0.51, so this is a priority call, not proof.
  It had been first because it was the easiest to parametrise, which was the wrong reason.
- phosphoramidate, mixPA_BN_one: below 2 in NH3. Not first choice; kept in reserve.
- **aminoborane: the only non-peptide candidate that passes in NH3 (2.3)**. Prefer isobutyl-rich sequences (pay 42-102 across the 8
  sequences). Costs more to set up: every boron parameter must be derived.
- All five fail in MeCN on burial. So MeCN is a poor stand-in for NH3 here: burying one isobutyl pays 7.6 kJ/mol in MeCN, 17.3 in NH3.
  Gate 3 should use explicit ammonia, not acetonitrile.
- Cold liquids: agreed, the bill is ~3x smaller at 77 K, and there the polar groups are the ones that bury. Not free, though: chains
  also stop rearranging (our 77-184 K MD was frozen), and the same mismatch makes the chain insoluble.

## 3. Checks on the coordinator's points
- Entropy arithmetic (15-25 J/mol/K): reproduced for 77, 94, 200, 240, 273, 400 and 450 K.
- V = 50 cm3/mol is low for isobutyl (about 82), and its mismatch with NH3 is about 14.5, not 10. That is 17 kJ/mol per group,
  so 3-4 of 12 groups fully buried cover the low bill. "A 12-mer can't pay by burial at 240 K" is too strong, but it is marginal once
  half burial is assumed.
- mPE folding "because it is rigid": not clearly. Its ring links turn almost freely, so its bill (39-59) is like the others'.
- Aggregation rule: too strict as stated. Stacking can also form between two mPE chains, so the rule would kill the control. Pairing also
  costs translational entropy, about RT ln(1/c), so a fold can win when dilute. Use it as a concentration limit, not a kill.
- Uniform-delta chains: agreed. Any apolar backbone (A1-A6) without side groups of a different delta is a solubility
  candidate only. For C5's attention.

## 4. Gate 1 rules (mPE only; fixed now)
Runs: helix8_s5 start, explicit solvent, 298 K, 1 bar; 2 x 50 ns acetonitrile + 2 x 50 ns chloroform. Only if gate 0 passes.
- Folded frame: d6 < 7.5 A AND at least 4 of 6 i/i+6 contacts. Window: the last 25 ns of each run.
- HOLDS: both acetonitrile runs folded in >= 50% of the window. MELTS: both <= 10% -> STOP: the explicit model fails its
  control too. Anything else: one more 50-ns run, then the majority of three decides; still unclear = stop, "not resolved".
- Early stop: both acetonitrile runs at 0% folded for 10 ns in a row with d6 > 12 A.
- Chloroform: RIGHT if its mean folded fraction is at least 25 points below acetonitrile. BACKWARDS if 25 points above -> STOP.
  Otherwise inconclusive (50 ns may be too short to melt).
- HOLDS is only a licence for gate 2 (fold from scratch), never proof of folding. Gate 3 needs gates 1 and 2.
- Interruptions: GROMACS checkpoint every 5 min, all runs resumable (-cpi). Checkpoints copied off this machine every <= 30 min to a
  separate branch, ws8-ckpt, that holds only the latest copy.

## 5. Update 15:02
- The coordinator withdrew two of its rule-outs (burial at 240 K; aggregation always wins). This screen never used them: it takes each
  group's own volume and each solvent's own mismatch, and section 3 already argued against both. The ranking is unchanged.
- No candidate is ruled out by this screen. It only sets the order: aminoborane, then mixPA_BN_one / phosphoramidate, then thiazyl_phos.

## 6. Hold on aminoborane (coordinator, 22 Dec 15:01)
- Its -[NHR-BH2]- backbone is C6's BN2. The coordinator reports that the chain can split without any NH3 at about +5.2 kJ/mol (1 M), so a
  dilute long chain would fall apart at equilibrium unless the splitting barrier is high. That barrier is not known yet.
- So: NO boron parameters and no explicit-ammonia setup until C6's split_BN2 result is in. A stable fold is moot if the chain isn't stable.
- If BN2 fails: mixPA_BN_one is 7 of 8 units the same backbone, so it is in doubt too. Next would be phosphoramidate, then thiazyl_phos.
- Gates 0-2 use mPE only and are not affected.
- (Partly SUPERSEDED, see section 7: the 'also slowly during synthesis' claim is withdrawn.) 22 Dec 16:20, literature from the coordinator (HANDOFF_DETAILED 9.4, main; not checked by me): polyaminoborane chains are cut by strong Lewis bases
  and revert to the cyclic trimer, also slowly during synthesis. No rate for ammonia. The hold stands. Note: mixPA_BN_one is 7 of 8 units B-N
  (pattern BBBABBBB in foldscreen.py), so it is exposed almost as much as aminoborane. The real B-N-free reserve is phosphoramidate, then thiazyl_phos.

## 7. Aminoborane hold re-based (coordinator, 22 Dec 16:25; replaces the reason in section 6)
- split_BN2 is in: 183.3 kJ/mol, a pass. NH3 attacking boron from behind: about 123, also a pass (C6's numbers, not checked by me).
- Neither tests the chain curling into the cyclic trimer, which is the route the literature shows. C6 is setting that calculation up.
  The HOLD now waits for that ring-closure barrier, not split_BN2. It costs nothing meanwhile: gate 3 needs gates 1 and 2 first.
- Withdrawn: "falls apart unprompted during its synthesis". Every documented case has an added reagent (carbene, silylamide, titanium
  catalyst). Aminoborane is untested on this one route, not shown to be fragile.
- phosphoramidate (PA1): acid-assisted route about 104 +- 15 against a target of 103-118. Not a failure, but no longer a safe fallback.
- Order unchanged: aminoborane, then mixPA_BN_one (mostly B-N) / phosphoramidate, then thiazyl_phos. Decide again when both barriers are final.

## 8. Backbone chemistry vs the screen (22 Dec 17:50; link_check.py on the real 12-mer repeat units)
C6 (via the coordinator, HANDOFF_DETAILED 9.6; preliminary, not checked by me): NH3 attacks the O-CH2-N carbon of the real phosphoramidate chain
at 64-84 kJ/mol against a target of 103-118: a fail. The weak feature is a carbon bonded to N and to another N/O. In our families:
| family | such carbons in the backbone, per 12-mer | in side groups | reading |
|---|---|---|---|
| phosphoramidate | 11 | 0 | fails as built; back only with C6's O-CH2-CH2-N version |
| mixPA_BN_one | 1 | 3 | one weak link per chain, plus the B-N question |
| aminoborane | 0 (no backbone carbon) | 3 | backbone not exposed; side group "s" is N-CH2-SH, same pattern with sulfur |
| thiazyl_phos | 0 (no backbone carbon) | 0 | not exposed to THIS failure; its S-N and P-N links have their own barriers |
- The screen did use the real repeat units (foldscreen.py), not simplified models.
- NEW flag: in aminoborane "s" sits on nitrogen (N-CH2-SH). Losing it would cut a side group, not the chain. Its N is bonded to
  boron and has no free lone pair, so it may be safer; not computed. Easy way out: sequences without "s", or a CH2CH2SH group.
- Order for gate 3 left open until C6 reports ring closure (aminoborane) and the CH2-CH2 variant. thiazyl_phos moves up on chemistry, though it stays
  last on folding. Nothing to do now: gates 0-2 are mPE only.
- Refinement from C6 (17:50): the reaction needs a nitrogen lone pair pushing out a good leaving group. Read from the repeat units (not computed):
  - phosphoramidate: O-CH2-NH, phosphinate oxygen leaves, nitrogen is free to push. The full weakness, 11 times.
  - mixPA_BN_one: its one site is O-CH2-N too (the good leaving group), but that nitrogen belongs to the next aminoborane unit and is
    bonded to boron, so it has no free lone pair. Probably weaker; same for aminoborane's N-CH2-SH side group. Both need a calculation.
  - thiazyl_phos: still nothing to attack this way. Now the only candidate free of both B-N and backbone carbon; its S-N and P-N barriers are not computed
    by anyone yet, so it is unexamined, not safe. Those barriers should come before any folding work on it.

## 9. [VOID, see section 10] Gate 1, acetonitrile, 23 Dec 23:40: split, third run needed
- Folded in the last 25 ns: acn_1 **0%** (unfolded for good at ~17 ns, d6 32 A), acn_2 **62%** (but only 49% in its last 5 ns, drifting open). Neither HOLDS nor MELTS.
- Checked: the unfolded chain never comes closer than 13.7 A to its periodic copy (209 frames per run, gate1/pbc.py), cutoff 9 A. Not a box artefact.
- Fixed before the run, following section 4: acn_3 = same start, box, settings, 50 ns, new seed (3017), last 25 ns. >= 50% folded: HOLDS by 2 of 3. <= 10%: MELTS by 2 of 3 -> STOP.
  Between: "not resolved" -> STOP. Whatever it says, a HOLDS would be weak (one run lost the helix and did not refold), and must be reported so.
- Order changed, not rules: acn_3 runs alone first; the chloroform runs (just started, checkpointed) resume only after a HOLDS, because either other outcome stops the gate.
- Torsion caveat stands (alkyne correction may favour the helix slightly), so it cannot be blamed for the melting.

## 10. GATE 1 ACETONITRILE RESULTS ARE VOID (24 Dec 15:45). Section 9 numbers must not be used
- All three production runs (acn_1 0%, acn_2 62%, acn_3 37%) ran at **~500 K on average (about 300-670 K)**, not 298 K; density 0.87 instead of 0.76 g/cc.
  By the rule they read "not resolved", but they are not a 298 K simulation and say nothing for or against the model.
- Cause (container 8's setup error): 3 fs steps need heavy hydrogens (3.024). ParmEd's HMassRepartition skipped the acetonitrile, whose residue was named SOL
  (treated as water), so its H stayed at 1.008. Equilibration used 2 fs and was normal (300 K). Temperature was never checked in production.
- Not affected: gate 0 (densities at 2 fs, 298.3 K / 298.1 K; torsion and dimer checks are static). Chloroform topology is right (residue CL3; 298.3-298.8 K).
- 150 ps stability tests running (as-is 3 fs / as-is 2 fs / heavy H 3 fs / heavy H 2 fs).
- 16:35 CORRECTION to the cause. Light solvent hydrogens are NOT the root cause: the rebuilt box with heavy H everywhere also failed (2 fs: density 0.38-0.88;
  2.5 fs: 820 K). One-change tests, heavy H, 2 fs, 60 ps: barostat every 25 steps (GROMACS default) FAILS (drift 168, P rms 2100); no barostat OK (2.4);
  barostat + thermostat every step OK (4.3; 298.4 K, 0.763 g/cc). Bigger neighbour buffer, tighter LINCS, straight C-C-N angle: all still fail.
  So the trigger is infrequent pressure coupling (nstpcouple=25) in acetonitrile; exact mechanism not established. Light H at 2 fs happened to be stable
  with nstpcouple=25 (gate 0 density, 298.3 K), light H at 3 fs was not. Chloroform was stable.
- Pass marks for the new settings, fixed before the test: mean T 298.15 +- 1 K, density 0.761 +- 1%, drift < 5 kJ/mol/ps per 1000 dof.
- 16:49, 180 ps tests at 3 fs against the pass marks: heavy H with coupling every step / every 3 steps / no barostat all FAIL (299.1-299.4 K, 0.782 g/cc, drift 12-13);
  light solvent H, coupling every step: passes narrowly (298.7 K, 0.768, drift 4.6). Chosen instead: **light solvent H, 2 fs, energy/thermostat/barostat every 4 steps**.
  That exact combination was not tested on its own; the guard on the first 25-min chunk is its test.

## 11. Gate 1 restarted (24 Dec 17:00). Rules of section 4 unchanged, all runs from scratch
- 2 x 50 ns acetonitrile, then as section 4; chloroform uses the same new settings. Same start helix and seeds (1017, 2017; third run 3017 if split).
- New guard (gate1/check1.py) after every ~25-min chunk: T 298.15 +- 1 K, density within 1% (acetonitrile 0.761, chloroform 1.469 g/cc), no 100-ps block above 303 K; else the driver stops.
  Checked: rejects the void run, passes the good ones. Verdict logic checked on six made-up cases.
