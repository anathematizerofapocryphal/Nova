# Cold-liquid track (ws7-cold, Container 7)

## 1. Validation of the dative composite (15 Dec ~04:40 UTC)
Composite: B3LYP-D3BJ/def2-TZVP // GFN2, GFN2 RRHO. Gas dH(298) for dissociation, compared with H.C. Brown's gas-phase values:

| pair | calc | exp | error |
|---|---|---|---|
| Me3N-BMe3 | 52.0 | 73.6 | -21.6 |
| Me3P-BMe3 | 66.6 | 69.0 | -2.4 |

The amine error is over the 15 kJ/mol limit, and the order is reversed: the composite makes P bind more strongly than N, but experiment says N > P.
The GFN2 B-N distance (1.72 A) is close to the gas electron-diffraction value (about 1.70 A), so geometry is probably not the main cause.
B3LYP is known to underbind crowded dative bonds, and D3 only partly fixes that. A check is running: DF-MP2 / SCS-MP2 / B3LYP-D3, all def2-TZVP and counterpoise-corrected, at the same geometries (cold/val_mp2.py -> val_mp2.txt).
Until that is in, read every BMe3 amine number as possibly up to about 20 kJ/mol too low. BH3 adducts are probably affected less (less steric crowding), but that hasn't been checked.
I haven't re-checked the Brown values against the primary papers (JACS 1940s-50s). They are the textbook numbers.

### Method check result (06:30 UTC; cold/val_mp2.txt)
Gas dH(298), kJ/mol, def2-TZVP, same GFN2 geometries, GFN2 thermal terms:

| method | Me3N-BMe3 (exp 73.6) | Me3P-BMe3 (exp 69.0) |
|---|---|---|
| B3LYP-D3BJ, raw (the composite) | 52.0 | 66.6 |
| B3LYP-D3BJ, CP | 48.8 | 63.8 |
| DF-MP2, raw | 97.1 | 96.3 |
| **DF-MP2, CP** | **71.1 (-2.5)** | **70.3 (+1.3)** |
| SCS-MP2, CP | 51.6 | 50.8 |

CP-MP2 gets both values and the N > P order right. B3LYP-D3 underbinds the amine adduct by about 20 kJ/mol.
How much to trust that:
- The MP2 BSSE is large (26 kJ/mol at TZVP). Full CP at triple-zeta usually underbinds a bit and raw MP2 overbinds, so part of this agreement is probably error cancellation.
- Two reference points are not a benchmark.

Decision: use CP-MP2/TZVP as a per-pair correction on top of the composite: corr = dE(CP-MP2) - dE(B3LYP-D3), with the thermal and solvation terms unchanged. cold/mp2_corr.py computes it for all 25 base pairs and 14 bulky pairs, and dative_window.py applies it automatically (USE_MP2=0 switches it off). Read the uncertainty on the corrected dG as roughly ±8 kJ/mol.

## 2. Which links fit each solvent's window? (MP2-corrected, 15 Dec ~12:40 UTC; full table in cold/summary_dative.txt)
dG_diss is in kJ/mol at 1 M. Windows from copycycle.req (L 3760, 1e5-yr climate), using three bounds:
- floor_slow: the coordinator's G_dec_min, i.e. ligation as slow as allowed.
- floor_fast: dative ligation is barrierless (diffusion), so the decay floor only has to clear the gap above that.
- ceil_perm: above this, the dissociation half-life is longer than 4.5 Gyr.

| solvent | floor_slow-ceil_perm | floor_fast | pairs inside (strict) | notable near misses |
|---|---|---|---|---|
| N2 77 K | 37.8-43.5 | 17.2 | OMe2-BF3 41.5, SMe2-AlMe3 43.0, SMe2-GaMe3 43.5, MeCN-GaMe3 38.8, OMe2-GaMe3 39.1 | NMe3-BMe3 55.8 (too strong) |
| CH4/C2H6 94 K | 46.3-53.3 | 21.2 | PMe3-BF3 51.4 (CH4); py-BMe3 47.5, PEt3-BMe3 50.7 | quin-BMe3 66.7 (too strong), 26lut-AlMe3 44.4, NMe3-BEt3 43.7 (just under) |
| CH4 111 K | 55.1-63.5 | 25.4 | quin-BMe3 63.1, PEt3-GaMe3 61.9, NEt3-GaMe3 57.5, PMe3-BEt3 56.8, py-BEt3 55.3 | NMe3-BMe3 50.4, MeCN-AlMe3 53.8 |
| C2H6 184 K | 91.6-105.3 | 42.5 | none | NMe3-BF3 91.0, SMe2-BH3 82.4 |

All rows are MP2-corrected (chain5 finished the last 5 pairs). Bulky groups added on BEt3 and GaMe3 open up the CH4 111 K window, which the base set nearly missed. Five links now sit inside it, spread over 55-62 kJ/mol.

What this says:
- BH3 adducts of N, P and S donors are permanent at every temperature here (89-153 kJ/mol). BH3 is only usable as a link at 184 K.
- BMe3 is the natural tuning family. Brown's F-strain effect works in the computation too: going from NMe3 to NEt3 drops gas dH by 25 kJ/mol (B3LYP vs B3LYP; MP2 for NEt3 is pending), and 2,6-lutidine gives no adduct at all. That reproduces his "no complex" findings for both.
- A third check against experiment: py-BMe3 comes out at 62.3 kJ/mol against Brown's 71.1 (-9 kJ/mol).
- A fourth: quin-BMe3 comes out at 84.5 kJ/mol. Brown and Sujishi (1948) measured about 83 kJ/mol (20 kcal/mol). I'm quoting that from memory, so it should be checked against the paper. Across four Brown adducts the corrected composite is within -9 to +1 kJ/mol.
- Bulk therefore tunes a link continuously across the 94-111 K windows (py, quin and PEt3 on BMe3).
- At 77 K the in-window links are the weak Ga/Al/BF3 pairs with ether, thioether or nitrile donors.
- Steric tuning is shown for BMe3. For Al/Ga, bulk lowers dH less (NEt3 vs NMe3, B3LYP vs B3LYP: -16 kJ/mol on Al, -11 on Ga), MP2-corrected: NEt3-AlMe3 still binds strongly (75 kJ/mol at 94 K), and 26lut-AlMe3 drops to 44 at 94 K (above the fast floor only) and 47 at 77 K (just over the N2 ceiling). It still has a GFN2 imaginary mode.

Caveats:
- AlMe3 and GaMe3 are taken as monomers. Real AlMe3 dimerises (about 40 kJ/mol per Al), so free-acid links would be weaker by roughly that much unless bulk prevents dimers. That is one more reason to use bulky Al.
- PMe3-AlMe3, PMe3-GaMe3, OMe2-GaMe3 and 26lut-AlMe3 still have a residual GFN2 imaginary mode (methyl rotor, worth a few kJ/mol).
- Solvation is PCM only. The MP2 correction is about ±8 kJ/mol. Most windows are only 6-14 kJ/mol wide, so any "inside" call is no better than "close".

## 3. Letters: can one set of readers tell letter bases apart and still sit in the window?
The rule: each reader acid must prefer its own letter base over every other letter in the set by at least ddG_min, and every correct pair must lie inside the window.
- Discrimination by itself is easy. The HSAB pairing of soft BH3/BMe3 with SMe2 against hard BF3/AlMe3 with OMe2 gives margins of 16-23 kJ/mol at every temperature, enough even for 184 K (17.8).
- Once each correct pair also has to sit inside the strict window, there is no 2-letter set at any temperature. The contrast comes from bonds that are either too strong (BH3-S, 91) or too weak (BMe3-S, 19).
- With the fast-ligation floor, two sets pass:
  - N2 77 K: {BMe3:SMe2 18.8, BF3:OMe2 41.5}, margin 17.0.
  - C2H6 184 K: {BH3:SMe2 82.4, AlMe3:MeCN 46.5}, margin 18.3, just over 17.8.
- The single-acid "spread" asked for (one reader, several bases) is large: 40-91 kJ/mol. A spread is not enough for copying, though. A copier needs complementarity, meaning each reader prefers its own letter, so the table above uses the stricter test.
- With only 2 letters, the error formula's factor 3 becomes 1, which lowers ddG_min by RT ln 3 (0.7 kJ/mol at 77 K). That doesn't change any of these verdicts.

## 3b. A four-letter dative alphabet in liquid ethane, ~150-170 K (22 Dec ~20:30; letters_ethane.py)

**Two pairs, four side groups: amine with R-BF2, and phosphine with R-BEt2.** All four can hang off a chain. Amines and phosphines don't bind each other, and nor do the two boranes, so each group has one partner, as in DNA. The sorting works because the amine clashes with the bulky ethyls on BEt2, while the soft phosphine binds BF2 poorly.

This is the first set I've found with both correct pairs in a strict window (CH4 111 K, margin 16.3 against 10.8 needed). At 111 K, though, wrong pairs take ~50 years to let go, so nothing could be proofread. Warmer ethane fixes that (models Me3N, Me3P, MeBF2, BEt3; kJ/mol):

| T | N:BF2 | P:BEt2 | wrong N:BEt2 | wrong P:BF2 | worst spread | needed | half-lives: N:BF2 / P:BEt2 / wrong N:BEt2 |
|---|---|---|---|---|---|---|---|
| 130 K | 59.8 | 54.1 | 37.6 | 10.9 | 16.5 | 12.6 | 2e6 yr / 1e4 yr / 1 day |
| **150 K** | 56.4 | 50.6 | 33.9 | 8.0 | 16.7 | 14.5 | 95 yr / 11 months / 45 s |
| **160 K** | 54.7 | 48.9 | 32.1 | 6.5 | 16.8 | 15.5 | 1.6 yr / 7 days / 2 s |
| **170 K** | 53.0 | 47.1 | 30.2 | 5.0 | 16.9 | 16.4 | 15 days / 6 h / 0.1 s |
| 184 K | 50.6 | 44.6 | 27.7 | 3.0 | 17.0 | 17.8 | 4 h / 6 min / 5 ms |

- Ethane is liquid from 90 to 184 K, and it is the liquid container 5 finds best for solubility (at 184 K, with neopentyl side chains; not checked at 150-170 K).
- Unpaired letters aren't dative adducts, so a single strand avoids most of the polarity problem in section 5. A paired double strand doesn't.
- The backbone would have to be covalent. Links made of the same groups would be mistaken for letters.

**What could break it:**
- **With Me3N the margin is thin:** 2.2 kJ/mol at 150 K and 0.5 at 170 K, on energies good to about 5. It rests on one number, the wrong pair Me3N-BEt3, which carries a +19 MP2 correction. Bulkier amines fix the margin at a cost, see below.
- Values between 94 and 184 K are straight-line interpolations.
- Half-lives are for single pairs. Several pairs in a row hold much longer, so separating the two strands is unsolved, as it is for every template in this project.
- R-BF2 and R-BEt2 might swap their F and alkyl groups with each other, and R-BF2 may attack a siloxane backbone. I haven't tested either; an all-carbon or carbosilane backbone looks safer.
- The joining step for a covalent backbone at 150-170 K isn't known.

**Bulkier amine (23 Dec, 04:15): Et3N makes the set robust, but moves it colder, to about 110-130 K.** Et3N stands for a -NEt2 group on a chain. The wrong pair Et3N-BEt3 all but vanishes, and the right pair Et3N-BMeF2 also loses 23-26 kJ/mol (I had guessed it would lose little; wrong).

| T | N:BF2 | P:BEt2 | wrong N:BEt2 | wrong P:BF2 | worst spread | needed | half-lives: N:BF2 / P:BEt2 |
|---|---|---|---|---|---|---|---|
| 111 K | 39.3 | 57.4 | 2.5 | 13.7 | 25.5 | 10.7 | 7 yr / 2e9 yr |
| **120 K** | 37.4 | 55.8 | 0.5 | 12.4 | 25.0 | 11.6 | 16 d / 4.6e+06 yr |
| 130 K | 35.5 | 54.1 | -1.7 | 10.9 | 24.5 | 12.6 | 3 h / 1e4 yr |
| 150 K | 31.4 | 50.6 | -6.1 | 8.0 | 23.5 | 14.5 | 6 s / 11 months |

- The spare margin is now 12-15 kJ/mol at 111-130 K, well outside the ~5 error, and wrong pairs let go in under a millisecond. By this test the sorting itself no longer looks like the weak point.
- The two right pairs are badly matched, though: about 18 kJ/mol apart. Where N:BF2 lives for hours, P:BEt2 lives for thousands of years. A bulkier phosphine might level them; Et3P is queued.
- Solubility is worse at 110-130 K than at 184 K, and container 5 hasn't tested ethane there. Bulk therefore trades accuracy against solubility. Me2NEt and MeNEt2 (queued) may land in between, near 130-150 K.
- Loose amine: exchange at Me3N-BMeF2 has dG_ex ~68 at 184 K (scan estimate) against 50.6 for simply falling apart, so free amine shouldn't shorten that pair's life. Not computed for Et3N.

## 4. Exchange barriers and link lifetimes with free base (22 Dec; table in cold/summary_lifetimes.txt)

> **Corrected 22 Dec, ~19:00.** Earlier versions used barriers from a small basis set (def2-SVP), which makes crowded exchange geometries look too stable. The table now has B3LYP-D3/def2-TZVP energies plus the SVP solvent shift (hump_tz.py), and MP2 where it was run. Every barrier that exists went up, by 6-17 kJ/mol. Me2O-BF3 and MeCN-GaMe3 changed verdict. The py-BMe3 row is not corrected (its scan is unusable anyway).

Identity exchange L + A-L → A-L + L, back-side approach. Method: a GFN2 scan of the new A-L distance, B3LYP-D3/def2-SVP/PCM energies to find the highest frame up to the symmetric point, def2-TZVP energy there, and GFN2 RRHO free energy at the highest frame. The result is an estimate, not a true TS: a scan maximum overestimates the electronic barrier, and MP2 was only run for three of them (range = without / with counterpoise). The full TS optimisation for Me3N/BMe3 is still running.

| free base, link | solvent | dG_diss | dG_exchange (1 M) | mechanism | half-life: no free base / 1 mM / 1 M (yr) |
|---|---|---|---|---|---|
| NMe3, Me3N-BMe3 | N2 77 K | 55.8 | 45-54 | interchange: old bond breaks once the new N reaches 2.9 Å | 1e18 / 4e16 / 4e13 |
| quin, quin-BMe3 | CH4 111 K | 63.1 | 66.5 | interchange at 2.8 Å, now above dG_diss | 3e9 at any base level |
| PEt3, Et3P-BMe3 | CH4 94 K | 50.7 | 75.6 | interchange, well above dG_diss: dissociation wins | 2e8 at any base level |
| PMe3, Me3P-BF3 | CH4 94 K | 51.4 | 70.2 | as above | 4e8 at any base level |
| py, py-BMe3 | CH4 94 K | 47.5 | ~99 (SVP) | not resolved: the old bond only snaps at 2.3-2.4 Å, so the hump is far too high | 3e6 at any base level |
| NEt3, Et3N-GaMe3 | CH4 111 K | 57.5 | 13 | associative (5-coordinate Ga); the barrier is all entropy | 7e6 / ~0.4 ms / ~0.4 µs |
| SMe2, Me2S-GaMe3 | N2 77 K | 43.5 | none | associative: the whole path lies below L + A-L, a stable 5-coordinate adduct (still 17-25 below in TZVP) | 4e9 / ~70 ns / ~0.1 ns |
| SMe2, Me2S-AlMe3 | N2 77 K | 43.0 | none | as above; Al(SMe2)2 is ~15 kJ/mol below the 1:1 complex (SVP, electronic) | 2e9 / ~70 ns / ~0.1 ns |
| OMe2, Me2O-BF3 | N2 77 K | 41.5 | 19-25 | associative | 2e8 / ~5 days / ~7 min |
| OMe2, Me2O-GaMe3 | N2 77 K | 39.1 | none | associative, 5-coordinate Ga | 4e6 / ~70 ns / ~0.1 ns |
| MeCN, MeCN-GaMe3 | N2 77 K | 38.8 | 12-27 | associative; highest at the symmetric 5-coordinate point | 3e6 / ~1.6 h / ~6 s |
| PMe3, Me3P-BEt3 | CH4 111 K | 56.8 | 69.3 | interchange, above dG_diss | 4e6 at any base level |

Half-life = ln2/(k_diss + k_ex[L]), capped at diffusion (1e10 /M/s). Where a range is given, the half-lives use its middle. The "no free base" column is the pure dissociation half-life from section 2.

What this says:
- **Boron with amines or phosphines is the only link class here with a high exchange barrier.** Four-coordinate boron has no room for a fifth donor, so exchange has to wait for the old bond to stretch. Me3N-BMe3 exchanges below its dissociation barrier, so free base does shorten its life, but only from 1e18 yr to about 4e16 yr at 1 mM.
- **Not shown: that free base is harmless for the bulkier boron links** (quinuclidine, PEt3, pyridine on BMe3; PMe3 on BF3). An earlier version of this section said so. Their scan barriers come out near or above dG_diss, but in these driven scans the old bond hangs on and then snaps, so the hump is an upper bound. An upper bound above dG_diss can't rule out a faster exchange path. The half-lives with free base in those four rows are therefore upper limits.
- **Sulfide and ether links to Al and Ga swap partners with no barrier at all.** The whole path stays 14-34 kJ/mol below the separated molecules even with the bigger basis, so this verdict is firm. With any free base around, bond strength doesn't matter for them: they last ~70 ns at 1 mM and would need under ~2e-18 M free base to last a year. They could only be fast, reversible reading contacts.
- **Et3N-GaMe3, Me2O-BF3 and MeCN-GaMe3 sit in between:** about half a millisecond, 5 days and 1.6 hours at 1 mM, on barriers uncertain by 10-15 kJ/mol. An earlier version said these also swap instantly. That was the basis-set error.
- Bulk: quinuclidine's barrier (66.5 at 111 K) is ~22 above Me3N's TZVP value (44.9 at 77 K). About 14 of that is electronic; the rest is mostly the temperature in the thermal term.
- Caveats: scan estimates, about ±10-15 kJ/mol (my judgement, not benchmarked). At 77-111 K that is a factor of roughly 1e5 to 1e10 in rate, so the lifetimes with free base are order-of-magnitude guides at best; the links with middling barriers are the most exposed. The scan for py-BMe3 looks badly behaved (high hump with an unstretched old bond), so read it as "unknown", not as 99. The MeCN-GaMe3 scan was first labelled "dissociative" as well: it was driven past the symmetric point, and the strain beyond that point was read as the barrier. For identity exchange only the frames up to the symmetric point count now. No other scan changes. The two SMe2 scans were first labelled "dissociative" by the code; they're actually barrierless, and the label has been fixed in exchange_bulky.py and lifetimes.py.

## 4b. AlMe3 dimerisation (Al2Me6, same composite, no MP2 correction)

- Gas dH298 for Al2Me6 → 2 AlMe3 is 76.8 kJ/mol. The experimental value I remember is about 81-85, which I haven't checked. If that's right, B3LYP-D3 is a little low here, as it is for the dative links.
- dG_dim (1 M standard state): 63.8 at 77 K, 60.2 at 94 K, 57.4 at 111 K, 45.9 at 184 K.
- Effect on Al links: if the freed AlMe3 dimerises, dissociation A-L → ½ Al2Me6 + L is downhill by an extra ½dG_dim. Every Al link is effectively ~29-32 kJ/mol weaker at 77-111 K and ~23 at 184 K. That's somewhat less than my earlier ~40 guess. It doesn't change the rate of bond breaking, only where the equilibrium lies.

Bonding check (22 Dec): scan_conncheck.py compared every frame of the 12 finished GFN2 exchange scans with its start complex. No bond other than the two that are meant to change was made or broken (summary_conncheck.txt).

## 4c. How much free base can a link tolerate? (22 Dec; base_ceiling.py, summary_base_ceiling.txt)

Same copy-cycle model as the windows (10 mM monomer, 3760-letter strand). Loss by exchange, k_ex[B], has to stay under the allowed decay rate. That limit depends on how fast ligation is, so there are two answers.

**If ligation is as slow as the model allows** (the strict windows), the minimum exchange barrier is floor + RT ln[B]:

| solvent | 1 mM free base | 10 mM | 1 M |
|---|---|---|---|
| N2 77 K | 33.4 | 34.8 | 37.8 |
| CH4/C2H6 94 K | 40.9 | 42.7 | 46.3 |
| CH4 111 K | 48.7 | 50.9 | 55.1 |

- **Me3N-BMe3 at 77 K now passes.** Its barrier is 45-54 against 34.8 at 10 mM, a margin of 10-19. The earlier "undecided" came from the small basis. With the lowest value and a further 15 off, it would still miss by 5, so this is likely, not certain.
- No bulky boron link sits in the N2 77 K window, so for those the test uses their own solvent's floor. Quinuclidine-BMe3 (66.5 against 50.9), Me3P-BEt3 (69.3 against 50.9), Me3P-BF3 (70.2 against 42.7) and Et3P-BMe3 (75.6 against 42.7) all pass by 15 or more. Pyridine's scan is too poor to use.
- Me2O-BF3, MeCN-GaMe3 and all the Al and Ga links fail this version by 8 kJ/mol or more.

**If ligation is barrierless** (1e10 /M/s, what a bare Lewis acid and base should do) and the free base is the monomers' own base end, the concentration cancels: more monomer means faster copying and faster exchange in the same proportion. What's left is a condition on the barrier alone: **dG_ex above 14.3 kJ/mol at 77 K, 17.6 at 94 K, 21.1 at 111 K.**
- Boron with amines or phosphines passes by 30 kJ/mol or more. That's solid.
- **Me2O-BF3 passes by 5-10 and MeCN-GaMe3 by about 5 (-3 to +13).** Both are inside the error, so call them possible, not proven.
- **Et3N-GaMe3 fails by 8** (13 against 21.1), also inside the error.
- **Me2S-AlMe3, Me2S-GaMe3 and Me2O-GaMe3 fail outright.** They have no barrier, and correcting the basis didn't give them one.

What this means for the cell: free base is not a hard ceiling for boron links as long as ligation is fast. It becomes one if ligation has to be slowed down, for example by capping monomers. If the cap is itself a base, each ligation is an exchange and releases one free base, so [B] climbs towards the monomer concentration.

Not covered: exposed letter bases on single strands are free bases too, at high local concentration, and the barriers here are for a link's own base only. "Upper bound" for the humps also holds only within B3LYP; MP2 can move them either way.

**Is the MP2 shift the same for every link? No.** Across the 46 pairs done, the correction to the bond strength runs from -17 to +19 kJ/mol. The +19 is specific to trialkylamines on trialkylboranes (Me3N, Et3N and quinuclidine on BMe3, Me3N on BEt3: all +19). Pyridines on boron get +8 to +11, phosphines on BMe3/BEt3 +2 to +5, and most BF3, Al and S/P-Ga links go down. For the links that fail or nearly fail the barrierless test it is small: Et3N-GaMe3 +2.0, Me2O-BF3 -3.5, Me2S-GaMe3 -5.1, Me2S-AlMe3 -7.2. These are shifts in the bond, not the barrier. A direct CP-MP2 check at the hump is the only real test:

| exchange | MP2 shift in the bond | MP2 shift in the barrier (without counterpoise) | dG_ex: SVP / TZVP / TZVP + MP2 | limit |
|---|---|---|---|---|
| Me2O at Me2O-BF3, 77 K | -3.5 | +6.4 (+1.1) | 1.6 / 18.3 / 19-25 | 14.3 |
| Me3N at Me3N-BMe3, 77 K | +19.1 | +9.0 (-0.2) | 38.6 / 44.9 / 45-54 | 14.3 fast, 34.8 slow |
| MeCN at MeCN-GaMe3, 77 K | +3.6 | -1.5 (-16.9) | 19.2 / 28.6 / 12-27 | 14.3 |

**So the barrier shift does not follow the bond shift**, and the bond numbers above can't be used to guess it. The basis-set correction (+6 to +17) matters at least as much as MP2 does, except for MeCN-GaMe3, where MP2 is very sensitive to counterpoise.

**What the barrierless case assumes.** The concentration only cancels if the same free base end does both jobs: a monomer's base end joins the strand's bare acid end, and that same kind of end attacks existing links.
- Tying up base ends (protonation, coordination to stray acids or AlMe3) slows joining and exchange by the same factor, so the ratio survives. Joining only becomes too slow if almost every end is tied up.
- It breaks if joining runs the other way round (strand base end onto a monomer's acid end), because then the two rates depend on different ends. It also breaks if a base that isn't part of the monomers is present.
- **The more serious threat is a base sitting on the acid ends** (trace ammonia, water or ethers, or other monomers). Joining a capped acid end is itself an exchange, not a barrierless step. If the cap binds like the link's own base, the step costs dG_ex: 45-54 kJ/mol for Me3N-BMe3 against a joining limit of 23.8 at 77 K, and 66.5 for quinuclidine-BMe3 against 34.8 at 111 K. Both are over the limit by more than the assumed error. The same high barrier that protects these links also blocks joining through a cap. So the scheme needs bare acid ends, or a cap that comes off more easily than the link itself. None of this has been simulated for a real contaminant.

## 4d. Can a pair fail as a link but still hold a fold? (22 Dec; contacts.py, summary_contacts.txt; answers main's section 9.1)

**Yes on the best estimates, but not robustly, and the contact chemistry has to be kept apart from the link chemistry, which is hard.**

**The bar.** For a 12-mer held by n contacts, I worked out what each contact must supply in two independent ways: (A) sharing out the 15-25 J/mol/K per residue bill in main 9.1, plus enough to be 99% folded; (B) loop closure with an effective concentration of 0.01-1 M, which uses no polypeptide number. For four contacts (8 of the 12 residues):

| solvent | A, kJ/mol each | B, kJ/mol each | must let go within a year: at most |
|---|---|---|---|
| N2 77 K | 4.2-6.5 | 2.8-5.7 | 26 |
| CH4 94 K | 5.1-7.9 | 3.4-7.0 | 32 |
| CH4 111 K | 6.1-9.4 | 4.0-8.3 | 38 |

With only two contacts, route A asks for about 8-13, 10-16 and 12-19.

**There is a ceiling as well as a floor.** A chain finds its fold by trying contacts and dropping wrong ones. In these liquids a contact above ~26-38 kJ/mol takes over a year to let go, so the chain sets in whatever tangle forms first. That rules out most of the strong pairs as contacts. The exceptions are the sulfide and ether pairs of Al and Ga, which swap partners without a barrier (section 4), provided a spare base end is nearby.

**What clears both limits** (strength inside a chain, kJ/mol, at 77 / 94 / 111 K):

| contact | in-chain strength | note |
|---|---|---|
| MeCN-BF3 | 15 / 19 / 19 | **not usable:** with R-BF2 it doesn't bind at all (-16 / -13 / -13) |
| Me2O-BMeF2 | 13 / 14 / 14 | weakest usable one that passes; both halves can be put on a chain |
| Me3P-BMeF2 | 16 / 19 / 19 | same |
| Me2S-BMe3 | 17 / 18 / 18 | both halves can be put on a chain |
| 2-picoline-BMe3 | 21 / 21 / 21 | same |
| Me2S-BF3 | 21 / 23 / 24 | **not usable:** with R-BF2 it drops to 2-3 |
| Et3N-BMe3 | 23 / 23 / 23 | same; rests on a +19 MP2 correction |
| MeCN-BCl3 | 24 / 29 / 29 | just too slow to let go at 77 K |

None of these is strong enough for the strict link window in any of the three solvents. Me2O-BMe3 (2-3) is too weak. Nothing I've computed lies between 3 and 15, so the exact lower limit is the calculated bar of about 4-9, not a measured pair.

**Why this isn't robust.**
- Section 2 leaves out the solvent contact lost when two groups press together. For links between separate molecules it nearly cancels (net -6 to +5 kJ/mol in xTB's hexane model), so section 2 stands. Inside a chain it doesn't, and each contact loses 7-17. The strengths above include that loss, but from hexane at 298 K, because no such model exists for liquid N2 or CH4. If the real loss is twice as big, Me2S-BMe3 falls to 5-6 kJ/mol, right at the bar, and a further 5 kJ/mol of method error removes it.
- BF3 and BCl3 can't be attached to a chain. The real unit is R-BF2, now computed as MeBF2 (22 Dec, 20:20), and it is **far weaker: about 20-40 kJ/mol less than BF3 with every base.** So the BF3 rows here and in sections 2-4 don't carry over to chains: Me2O-BF3 (41.5 at 77 K) becomes 10.4, and Me3P-BF3 (51.4 at 94 K) becomes 15.1. R-BCl2 isn't computed. Only the BMe3, BEt3 and MeBF2 rows are fair stand-ins.
- Free monomers and other chains can make the same contacts. If they do, the chains clump instead of folding. Nothing here tests that.

**The harder problem: contacts must ignore the links.** A link needs a stronger base or acid than a contact does, and a strong base is strong towards nearly every acid. So free monomer ends tend to cap the contact groups. Of the links in the strict windows at 77-111 K, one set stays sorted with a wide margin (the next best, Ga links with Me2S-BMe3, have 18 or less, and there a loose Ga end takes the sulfide by 25): **Me2O-BF3 as the link with Me2S-BMe3 as the contact at 77 K** (39 kJ/mol against swapping partners). It works because BF3 prefers oxygen and BMe3 prefers sulfur. Me2O-BF3 looked like it failed the free-base test in 4c; with a better basis set it now narrowly passes. Even so, loose BF3 ends would compete evenly for the sulfur, and BF3 can't sit in a chain. Boron-amine and boron-phosphine links, the ones that survive 4c, have no such partner among the pairs computed: their free base ends would take the contact acid by 41 kJ/mol or more.

**What I'd do with this.** The clean version is a backbone that isn't dative at all (container 5's apolar chains), with R-BMe2 and sulfide or hindered-pyridine side groups as the contacts. That removes the clash. It still needs a covalent joining step that runs in the cold, and a check of folding against clumping.

## 5. Putting it together: which cold liquid? (22 Dec ~19:30; polar_link.py, summary_polar.txt; solubility from container 5, ws5-cryo at 18:40)

**None of them works with both a dative backbone and dative letters.** There are two partial fits:
- **Dative letters on a covalent backbone, in ethane at ~150-170 K (section 3b). This now looks like the better one.**
- Dative links joining larger covalent blocks, in methane at 111 K. The rest of this section is mostly about that one.

| liquid | soluble backbone (container 5) | chain-capable links in the strict window | free base | overall |
|---|---|---|---|---|
| N2 77 K | none | MeCN-GaMe3; also Me2S-AlMe3, Me2S-GaMe3 and Me2O-GaMe3 | MeCN-GaMe3 about 5 above the limit, inside the error; the other three fail outright | out, on solubility |
| CH4 94 K | one marginal design | Et3P-BMe3, py-BMe3, THT-AlMe3 | Et3P-BMe3 passes; the other two are unknown | links fine, solubility nearly out |
| **CH4 111 K** | marginal | quin-BMe3, Me3P-BEt3, Me3N-BMeF2, py-BEt3, dmap-BMe3 and others | quin and Me3P pass clearly | **best fit, but marginal** |
| C2H6 184 K | passes with neopentyl side chains | none (quin-BF3 is in the window, but BF3 can't sit in a chain) | not computed at 184 K | best solubility, wrong links |

In ethane at 184 K, quin-BMe3 (49) and a few others clear the weaker "fast joining" floor (42.5). But quin-BMe3 comes apart with a half-life of about 20 seconds there. A long chain would break every few milliseconds and last only by being copied at close to diffusion speed. I don't find that believable.

**Every dative link makes the chain more polar, and apolar liquids tolerate little of that.**
- The link carries a dipole of about 4.5 D (GFN2 gives 4-6, and reads roughly 20% high against the measured Me3N-BH3 and Me3N-BF3 values I remember).
- To keep chi below 0.5 in methane at 111 K, each link needs at least ~580 cm3/mol of chain around it in the most favourable case, and 1,600-6,300 with less generous settings. Ethane at 184 K is much the same. One of container 5's shelled units is ~200.
- So **at best one bond in three can be dative, and more likely one in 8-30.** A chain with a dative link at every unit won't dissolve. This is a rough dipole-to-solubility rule (Hansen-Beerbower, room temperature), and the spread shows how rough.
- Links also stick to each other. A pair of Me3N-BMe3 units binds ~7 kJ/mol more tightly than its all-carbon twin (Me3C-CMe3), and quinuclidine-BMe3 does the same. That is as strong as the fold contacts in 4d, so link-rich chains would tend to clump.
- I tried to design around it: DABCO with a borane on each end has zero net dipole. It doesn't help much. The pair excess is still ~8, because the charges are close to the surface even when they cancel overall. Spread over two links it is about half as much per link.

**Dative letters clash with dative links.** At 111 K the letter pairs with enough spread (AlMe3 or BCl3 with nitriles or sulfides) use acids that bind the link bases far more strongly than their own letter: AlMe3 holds Me3P by 69 and Me3N by 93, against 54 for its letter MeCN. Any free link base would jam the letters. It is the same sorting problem as in 4d. So a cell can use dative bonds for links or for letters, not for both. (The pair with unusual preferences did turn up, in 3b. It gives letters, but links made of the same groups would still clash with them.)

**If the links are to be dative, I'd propose:** covalent blocks of ~3 or more shelled units, each carrying several letters that aren't dative, joined by quinuclidine- or phosphine-boron links in methane at 111 K. Copying would then join blocks rather than single letters. The acid ends must stay bare (4c).

**What could overturn this:** container 5's methane result is itself marginal and moved twice today; the links are small models (Me and Et groups), not chain units; the polarity rule is rough. The cheapest decisive test is the measured solubility of an amine-borane or phosphine-borane such as Me3N-BMe3 in liquid methane or ethane. I haven't searched for one.
