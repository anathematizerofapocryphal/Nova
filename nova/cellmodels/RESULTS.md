# Cell-level models (container 0, 14 Dec): A3, A4, A6, A8 of CELL_GUIDELINES
These are cheap models run with rough inputs. Their job is to show which chemistry numbers matter and what they must be, not to give final values.

## A6 + A8: copy speed vs link decay vs reader error (copycycle.py, table in copycycle.json)
Model:
- Processive copying, one catalysed ligation per letter; strand breaks at L·k_dec.
- Copies per strand lifetime: R0 = k_lig/(L² k_dec). Error per letter: e = 3·exp(-ddG/RT), no proofreading.
- Survival condition: ln R0 > eL. Target: 10 % of copies carry an error.
- Copying must fit 1e3 generations inside a 1e5-yr climate window. Activated monomer at 0.01 M.

Results:
- **Each link must last about 1.4 × L × (copy time).** This holds at any temperature: a link must outlive roughly L copy cycles. At 1e4 letters and a 100-yr copy that means 1.5e6 yr; at a 1-day copy, about 40 yr.
- **Barriers needed in NH3, 240 K, L = 1e4:**
  - catalysed ligation ≤ 74 kJ/mol;
  - link decay ≥ 122 kJ/mol for a 100-yr copy, or about 101 kJ/mol for a 1-day copy;
  - reader ddG ≥ 25 kJ/mol;
  - drive per link ≥ 38 kJ/mol.
  Splitting the genome into 1e3-letter pieces lowers these to ddG 21 and drive 29.
- **The drive floor (A8) equals RT(2 ln L + eL + ln 2).** It grows with the length of each piece, not the whole genome. Over 1e3 → 1e5 letters it rises from 29 to 47 kJ/mol at 240 K. Against container 4's currency window of -25 to -60 kJ/mol, only the stronger currencies work unless the genome is split into pieces.
- **Cold liquids need nearly barrierless link formation.** Maximum ligation barrier for L = 1e4: N2 77 K 23, CH4 111 K 34, C2H6 184 K 57 kJ/mol. The link must still resist decay by about 15 kJ/mol more than that (38, 56, 93). At 77 K the whole working window is 23-38 kJ/mol. That is coordination or charge-transfer bond strength, not covalent. A covalent nova chain in liquid N2 or CH4 cannot copy itself within a climate window unless a catalyst brings ligation barriers down to about 20-35 kJ/mol.
- **Reader accuracy:** ddG needed is 21-25 kJ/mol at 240 K. Container 3's ideal window (ddG ≥ 18) is a little low for 1e4 letters without proofreading. Either the genome is split into pieces or there is some proofreading.

## A4: property constancy of the carrier (constancy.py; input: container 5 SMD solvation of letters and monomers)
| solvent | worst single-letter swap | letter pairs within 1 RT |
|---|---|---|
| N2 77 K | 23 RT | p/s |
| CH4 111 K | 19 RT | a/p |
| C2H6 184 K | 12 RT | a/p, a/s |
| CO2 250 K | 8 RT | a/p, a/s, p/s |
| NH3 240 K | 18 RT | none |
| S8 400 K | 9 RT | a/s |

- The imidazole letter (b) causes most of the spread everywhere.
- The backbone's solvation per unit (-7 to -35 kJ/mol) does not outweigh it.
- A single a↔b swap changes partition or interface binding by e^8 to e^23, so with the a/p/b/s set the carrier fails A4 in every solvent tested. Colder is worse, because RT is smaller.
- **Design consequence:** the carrier and the protein need different letter sets.
  - The protein keeps the spread set.
  - The carrier needs letters with matched solvation but different shape or binding. Candidates exist in apolar liquids (a/p/s in CO2; a/p in CH4 and C2H6). None exist in NH3 from this set, so NH3 carrier letters must be redesigned.
- Caveats: SMD is a 298 K parameterisation (unreliable at 77-111 K), additivity is assumed, and solvation stands in for all physical properties.

## A3: autocatalytic closure (raf.py, raf.json)
Setup: a polymer model with alphabet 2 or 4, length ≤ n (up to 25k reactions), food = length ≤ 2 and random catalysis. Results:
- **A self-sustaining set appears (with 50 % probability) once each molecule catalyses about 1.1-1.9 of the network's reactions on average.**
  - This holds for both alphabets.
  - It is slightly higher (1.5-1.9) when only the longest molecules can catalyse.
  - The very small A = 4, n ≤ 5 cases are artifacts of the food set being a large fraction of the network.
- Per (molecule, reaction) pair, the probability needed falls as 1/R (5e-5 at 25k reactions).
- Real proteins are specific: random sequences with any given function are about 1e-11 (Keefe & Szostak 2001, binding).
- **So the nova cycle cannot rely on random catalysis.** Closure must come from a small set of catalysts coded in the carrier, one per core reaction.

Next step: an explicit nova network that lists every core reaction and asks which catalysts must exist. That lists every catalyst the nova cell must encode.
