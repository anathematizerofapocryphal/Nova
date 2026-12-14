# Heredity without pairing (original simulations)

User direction (2026-12-09): letters can be complex (whole multi-part units, like a nucleotide); letter-letter pairing
is not required; go beyond published work with new simulations.

## What heredity needs (no pairing assumed)
A population of entities with many distinct stable types, where each type biases production of more of its own type
from shared feedstock, faithfully enough that types persist (error per generation << 1), with rare type changes
(mutation), and a type space large enough for open-ended variation (unlimited heredity).

## Mechanisms that copy without pairing
M1 Stacking self-templating (Otto-type fibres; Meijer-type supramolecular polymers in alkanes): a complex letter =
   a ring (or plate) built from k building blocks in a sequence; the top of a fibre selects the next ring by
   whole-face complementarity; fragmentation multiplies ends. No letter pairs: the whole face is read at once.
M1b Succession codes: if ring X prefers ring Y on top and Y prefers Z..., the fibre grows a periodic stacking
   sequence (a soft-matter polytype). Heritable units = cycles of the best-successor map.
M2 Conformational (prion-like) inheritance: one covalent chain, many folds; a fibre end converts incoming chains
   to its own fold. Genome and catalyst in one object.
M3 Reader-catalyst copying: a processive catalyst whose monomer selectivity is modulated by the local template
   structure (mapping, not pairing).
M4 Maintenance copying of marks on a symmetric scaffold (methylation-like).
M5 Crystal/epitaxy genes (polytypes, chain-width sequences) in melts and fluxes.

## Simulation 1: stack heredity capacity (stack_heredity.py)
Blocks with contact energies from our non-H-bond screen (GFN2-xTB, ALPB hexane, nonhb/): pi-acid A (TCNE-like),
aromatic donor D (pyridine-like), chalcogen sigma-hole S (thiadiazole), azine Z (triazine), neutral N (benzene).
Stacking contact = lambda x docked pair energy (geometric constraint; lambda scanned 0.25-1).
Rings = necklaces of length n over the blocks. E(Y on X) = best registry (rotation, flip) of summed contacts.
Outputs per (n, lambda, T): number of ring types, growth-feasible types, heritable homo-fibre types (error per
addition < 1e-2 with all types in the pool), heritable succession cycles, bits = log2(count).
Simulation 2 (next): explicit stochastic fibre population with dynamic covalent ring exchange, fragmentation and
serial transfer: does a seeded type take over and persist against spontaneous nucleation and drift?
