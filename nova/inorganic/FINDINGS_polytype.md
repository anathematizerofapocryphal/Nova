# Inorganic I1: stacking-sequence (polytype) genes. Findings so far (9 Dec, ~15:20 UTC)

## Idea
Close-packed crystals (SiC, ZnS, CdI2, PbI2, micas, MoS2) can stack layers in many sequences (polytypes). Each layer
is 'h' or 'c' (1 bit/layer, any sequence allowed). Known long periods reach hundreds of layers (SiC 594R).
A screw dislocation whose Burgers vector spans b layers turns the crystal into one helical sheet. Growth at the
step adds material *laterally* to the existing riser, so the b-layer sequence is copied by geometry, not by a
pairing energy. This is Frank's (1951) explanation of polytypes. Cairns-Smith proposed such crystals as genes
but nobody quantified the copying.

## Simulation (polytype.py): solid-on-solid growth Monte Carlo with A/B/C positions on every atom
- Lateral bond J (kT); a neighbour in the wrong close-packing position bonds only J(1-f) (partial-dislocation core).
- Stacking preference eps for h vs c (real SiC/ZnS: eps ~ 0, stacking-fault energies of a few mJ/m^2).
- Copy fidelity = probability that a grown layer's h/c character equals the one b layers below.

Pilot (L=32, 12 grown layers):

| J | f | drive (kT) | screw b=4 fidelity/layer | flat crystal (b=0) |
|---|---|---|---|---|
| 3 | 1.0 | 0.3 | 0.9998 | (no growth) |
| 3 | 1.0 | 0.8 | 0.86 | 0.47 (random) |
| 4 | 1.0 | 0.8 | 0.9995 | no growth in 8000 sweeps |
| 4 | 0.75 | 0.8 | 0.9995 | no growth |
| 4 | 1.0 | 2.0 | | 0.49 (random) |

Result: screw dislocations copy the sequence almost perfectly while the drive is below the threshold for
nucleating islands on the terraces. Above it, islands start new layers in random registry and copying collapses
to chance (0.5). A flat crystal never copies: each new layer's registry is a coin flip.
### Production scan (323 runs, L = 40, 20 grown layers, 2 seeds; polytype/scan1.jsonl) - finished
Drive values at which a screw-dislocated crystal both grows and copies with fidelity >= 0.99 per layer:

| J (kT) | f | b = 4 | b = 6 | flat crystal starts growing at |
|---|---|---|---|---|
| 3 | 0.5 | none (0.985-0.994 at 0.2) | none | 0.6 |
| 3 | 1.0 | 0.2-0.6 | 0.2-0.4 | 0.6 |
| 4 | 0.5 | 0.4 | 0.4 | 1.4 |
| 4 | 1.0 | 0.4-1.0 | 0.4-1.4 | 1.4 |
| 5 | 0.75 | 0.6-1.4 | 0.4-1.4 | > 2 |
| 5 | 1.0 | 0.6-1.4 | 0.4-2.0 (grid edge) | > 2 |

- The window's top edge is where islands nucleate on the terraces (the flat crystal starts to grow), and it rises
  roughly as J^2 (about 0.5, 1.2 and >=1.4-2 kT for J = 3, 4, 5), as classical 2D nucleation predicts
  (barrier ~ J^2/drive). Extrapolated to real J ~ 10-30 kT, the top edge lies far above natural supersaturations
  (> 10 kT), so **copying holds under essentially any natural growth condition.**
- A wider wrong-position penalty (f -> 1) widens the window; longer genes (b = 6) copy at least as well as b = 4.
- Stacking bias: eps = 0.5 kT per h-layer atom leaves copying intact (1.0000 and 0.9999). For eps >= 1 kT, a
  sequence containing h layers cannot grow at drive 0.6 and the crystal dissolves instead: an energy bias selects
  the lowest-energy stacking and erases the gene. Real SiC/ZnS stacking-fault energies correspond to ~0.005-0.04 kT
  per atom at 240 K, well inside the safe range. Polytype genes need near-degenerate stacking energies, which is
  exactly why such crystals are polytypic.

### Real-system scale
In solution growth, the lateral bond is roughly an interfacial energy times the area per site:
0.3-0.9 J/m^2 x (0.3-0.38 nm)^2, which gives 0.2-0.6 eV, i.e. **J ~ 10-30 kT at 240-300 K**. A unit in the wrong
close-packing position can't bond to its neighbours properly, so f ~ 1. The simulation already reaches 0.9995
at J = 4, so for real crystals the per-layer copying error is negligible. Heritable change then comes only
from (i) island nucleation at high supersaturation and (ii) dislocation events (new dislocations at faulted
inclusions; two same-sign dislocations merging into one with b = b1 + b2, which concatenates two sequences,
a form of recombination). Storage is effectively permanent: changing a stacking needs partial-dislocation glide,
and SiC polytype transformations need temperatures above ~2000 C.

## Reading test: can the stacking pattern set a polymer's stereochemistry? (tactic_bh.py)
Model: poly(acrylonitrile) 4-mer whose nitrile N atoms coordinate surface atoms of successive layers on a SiC
prism face (zigzag where a layer is h, straight staircase where it is c; 2.52 A per layer, one monomer per layer).
Coordination is a flat-bottom spring (2.0-2.2 A, K = 10 kcal/mol/A^2); the surface is a wall. MMFF94; global
search by basin hopping (30 embeddings + 250 hops); 3 independent seeds agree to <= 1 kJ/mol
(plain random embedding with 40-300 conformers was NOT converged: two seeds disagreed by > 10 kJ/mol).

Flexible coordination (bending free), lowest stereosequence by template interior:

| interior | winner | margin (kJ/mol) |
|---|---|---|
| cc | rrr | 12.5-13.5 |
| hh | rrr | 10.3 |
| hc | rrr | 7.4-7.5 |
| ch | rmr | 5.1 |

Information transferred I(template; stereo) = 0.78 bits of 2 at 240 K, 0.81 at 94 K: the chain mostly follows its
own syndiotactic preference and only detects a c-then-h boundary. A floppy anchor absorbs the zigzag/staircase
difference.

**Correction: the flexible result used an unrealistic geometry.** In those minima the nitriles lie sideways on the
sites (site-N-C angle 60-75 deg); real nitrile coordination is end-on (165-180 deg). Forcing end-on coordination at
*every* layer costs ~90 kJ/mol of strain: one monomer per layer is too dense to be physical, so the 0.8-bit result
is withdrawn.

Realistic reader (bh_alt, 1 seed; MMFF94 + basin hopping): 5-mer with units 0, 2 and 4 coordinated end-on to sites
on layers 0, 2 and 4 (angle restraint ~16 kcal/mol/rad^2 outside 165-180 deg). All 8 interior stacking patterns
of layers 1-3 x 16 stereosequences. Best-chain strain ~17 kJ/mol (physical).
- **Every template selects the same chain (rrrr, syndiotactic)**, by 2-5 kJ/mol. The rrrr energy differs between
  templates by at most 2.2 kJ/mol.
- **Information read: 0.03-0.05 bits of 3** (94-240 K). The reader is blind to the stacking pattern.

### Conclusion of the reading test
A flexible sp3 polymer cannot read crystal stacking through its stereochemistry: torsional freedom lets every
stereosequence fit every template, and the chain's own syndiotactic preference wins. The 0.3 A / 110-vs-180 deg
geometric signature of h versus c layers is real, but a reader needs a **rigid** frame (fused rings, a ladder
polymer, or a rigid inorganic chain) to feel it. Testing that is the next step for polytype readout. Meanwhile the
cation-pattern genes, read by direct metal-ligand selectivity, are the stronger route to translation
(readout.py DFT running).

## Phenotype (polytype_bands.py, polytype_pheno.py)
- 1D tight-binding conduction-band model along c, calibrated on 8 measured SiC polytype gaps:
  **40 meV rms with 3 parameters** (onsite h term +1.98 eV, h-h term -1.07 eV, hopping 1.82 eV from m_par = 0.33).
- Check: a single Shockley stacking fault in 4H-SiC is predicted to be a 0.46 eV quantum well that emits at
  ~2.80 eV. Observed ~2.9-2.95 eV (420 nm band). Right sign and roughly right size; overbinds by ~0.1 eV.
- Gene-space map, all sequences with b = 1-14 (2,538 genotypes, 11.3 bits stored):
  - only 64 distinct gaps at b = 14 (10 meV bins);
  - **expressed phenotype entropy 5.4 bits**;
  - the number of distinct phenotypes grows roughly linearly with b while genotypes grow as 2^b/b, so the
    expressed fraction collapses.
- Selection test: photochemical energy-harvest fitness under stellar blackbodies (3000-7000 K). Every SiC gap
  (2.4-3.3 eV) lies above the harvest optimum, so **every star selects plain 3C (all c), the sequence with zero
  information**. Energy-harvest selection *erases* polytype information.

## Verdict so far
Polytype genes are the best inorganic **storage and copying** system found in this project: topological copying,
permanent storage, recombination by dislocation merging, hundreds of bits per gene. But they are **nearly mute**:
the sequence acts on the world through one or two bulk numbers (gap, quantum-well levels), so selection can't see
most of the bits and tends to push toward the simplest sequence. That is a ceiling on complexity unless a *reader*
exists: some process that maps the local sequence to local chemistry. Candidate readers to test next:
(a) step-edge chemistry on the spiral, since terraces in an n-layer period expose n different step structures
(seen as alternating step velocities on 4H-SiC); (b) cation-ordering genes read by HSAB ligand selectivity
(inorganic/readout.py, DFT queued).
