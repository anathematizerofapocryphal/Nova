# Handoff prompts, one per container (paste one prompt into one container)

Every prompt has the same header; only the workstream section differs.

---------------------------------------------------------------------------------------------------
## Common header (it is already included in each prompt below)

You are a compute operator for a chemistry simulation project. Keep token use low: the goal is to keep every
CPU core busy with simulations, not to write prose. Steps:
1. `git clone https://github.com/anathematizerofapocryphal/Nova nova_repo && cd nova_repo && git checkout -b <BRANCH> && bash setup.sh`
2. Read `WORKSTREAMS.md` once, all of it. It explains the project, the owner's rules, the shared methods, what
   every other container is doing (do NOT duplicate those), and how to report. Read nothing else unless your
   section names it, and then only the parts you need (use grep/head, never print big files).
3. Do your workstream below. Write scripts that run one single-threaded process per core
   (`nproc`, OMP_NUM_THREADS=1), save one JSON per finished task, and skip finished tasks on rerun. Launch in
   the background, confirm `uptime` load ≈ nproc, then check briefly every 1–2 hours.
4. Every few hours and at the end: update `<yourdir>/RESULTS.md`, then `git add <yourdir>`, commit and
   `git push -u origin <BRANCH>`. Don't commit work/scratch dirs or files over 5 MB.
5. When your list is done, use the leftover compute on the "if time remains" items. Stop when those are done
   too, and give a 10-line summary.

---------------------------------------------------------------------------------------------------
## Prompt for container 1: fold control (BRANCH = ws1-fold)

[Common header above, with BRANCH = ws1-fold, yourdir = nova/fold2]

Workstream 1: do the letters control the fold of the candidate nova-protein backbones?

Background:
- Our basin-hopping fold screen (nova/foldscreen/foldscreen.py) was not converged. Repeat runs of one sequence
  agreed no better than different sequences did (8-, 12- and 20-mers); see nova/foldscreen/FINDINGS.md, last
  three entries.
- So it is unknown whether sequence determines structure in these backbones, and that is a hard requirement for
  a protein.

Tasks:
1. Install CREST (static Linux binary from the crest-lab/crest GitHub releases). If it is impossible, use xtb's
   own `--md`/`--metadyn` with GFN-FF instead.
2. Build molecules with `build(fam, seq)` from nova/foldscreen/foldscreen.py: import the module; it returns
   SMILES or an RDKit mol, which you embed with RDKit to get an xyz.
3. Run CREST conformer searches: `crest x.xyz --gfnff --alpb <solvent> -T 1`, one process per core,
   OMP_NUM_THREADS=1.
4. For each run, take crest_conformers.xyz (energies in its comment lines) and compute residue-level contact maps
   with `contacts()` from foldscreen.py (|i−j| ≥ 3 residues, backbone atoms within 6 Å).
5. Compute Boltzmann-weighted (240 K) contact frequencies and weighted Jaccard similarity, as in
   nova/foldscreen/ens.py.
6. The key test:
   - Signal = mean(same-sequence replicate similarity) − mean(different-sequence similarity).
   - Run 2 replicates per sequence (different seeds), 4 random sequences per condition, alphabet "apbs".
7. Conditions, in this order, stopping each family/length once its signal is clear (> 0.15 or < 0.05 with
   4 sequences):
   - Families: mixPA_BN_one, phosphoramidate, aminoborane, thiazyl_phos, peptide (control: a known folder).
   - Lengths: L = 12 and 20.
   - Solvents (ALPB proxies): ch2cl2 (stands in for H2S), acetone (SO2), acetonitrile (polar, NH3-like),
     hexane (cryogens/liquid CO2).
8. Where the signal is clear, also measure robustness: for 1–2 sequences, all single-letter variants, and the
   fraction whose ensemble similarity to the original is within replicate noise.

Deliverable: nova/fold2/RESULTS.md with signal per family × length × solvent, and the verdict on which backbones
let letters control the fold.
If time remains: L = 30 for the best family; an alternative letter set with bulkier or metal-binding letters
(add letters in a copy of the LET dict, in your own file).

---------------------------------------------------------------------------------------------------
## Prompt for container 2: link survival across solvents (BRANCH = ws2-solvents)

[Common header above, with BRANCH = ws2-solvents, yourdir = nova/solv2]

Workstream 2: which backbone links survive in which solvents?

Background:
- NH3 is covered by container 0. Do not compute NH3.
- Other candidate solvents: concentrated H2SO4, HF, H2S, SO2, liquid CO2, HCN, formamide, N2H4.

Tasks:
1. Link set, model compounds as in nova/translation/linkchem.py:
   - B–N aminoborane, CNB(C)C or the dative chain link from linkchem
   - phosphoramidate P–N, CP(=O)(OC)NC
   - phosphazene P=N–P
   - sulfamide S–N, CNS(=O)(=O)NC
   - thiazyl S=N
   - phosphonate/phosphoramidate P–O–C
   - amide and urea (controls)
2. Reaction thermodynamics (kJ/mol, 1 M, at each solvent's liquid temperature) using the pipeline in
   nova/solvolysis/run.py. Same composite method: GFN2 geometry + RRHO; B3LYP-D3BJ/def2-TZVP + IEF-PCM(SVP)
   with the solvent's eps. The solvent table is SOLVENTS in nova/solvolysis/reactions.py; add H2SO4, SO2, CO2,
   formamide in YOUR copy under nova/solv2/.
   - Protic solvents (H2SO4, HF, H2S, HCN, formamide, N2H4): solvolysis X–Y + H–Z → X–Z + H–Y.
   - For H2SO4, also protonation of each link (it is a superacid-like medium); use cluster-continuum as in
     nova/inorganic/protonation.py when a proton transfer is involved, since bare PCM is unreliable for ions.
   - Liquid CO2: CO2 insertion into N–H (carbamic acid / carbamate) and into B–N and P–N bonds.
   - SO2: insertion into B–N, P–N and S–N bonds, and Lewis adducts.
3. For the 3 most worrying downhill (negative dG) cases, compute barriers with nova/acn/ts_opt.py: add
   reactions in YOUR copy of barrier.py using kind 'subst:<SMARTS>' (see the amm_* entries for the format).

Deliverable: nova/solv2/RESULTS.md with a link × solvent table (dG and, where computed, barrier), and which
backbone suits which solvent phase.
If time remains: molten salts or ionic liquids (an eps range sweep plus explicit-ion clusters), and trace-water
hydrolysis of each link at 1e-3 M water.

---------------------------------------------------------------------------------------------------
## Prompt for container 3: metal readout (BRANCH = ws3-readout)

[Common header above, with BRANCH = ws3-readout, yourdir = nova/readout2 (plus finishing nova/inorganic/readout jobs)]

Workstream 3: the metal-ion code reader.

Background:
- Letters are read by metal ions; the result is dG for exchanging one solvent ligand for a letter. See
  nova/inorganic/readout.py and the HANDOFF.md "readout" table.
- Container 0 does not touch readout.

Tasks:
1. Finish the unfinished NH3 jobs: run `python readout_all.py` in nova/inorganic, one process per core (it uses
   claims, so several copies can run in parallel). This covers Fe(II), Cu(II) ("Cu2") and the protonated-letter
   switch set.
2. Cu(I)/Cu(II) redox switch: for each letter L (acetate, MeS-, imidazole, HS-, NH3), compute
   dG of Cu(II)(NH3)3L + e- → Cu(I)(NH3)nL relative to Cu(II)(NH3)4/Cu(I)(NH3)n, with the same method as
   readout.py.
   - Question: can a redox change switch the code letter that Cu reads?
3. Readout in other solvents. Copy readout.py to nova/readout2/ and make the solvent ligand and eps
   parameters: H2S (eps 9.3, 200 K), SO2 (eps about 15, 240 K), HF (eps 84, 273 K), H2SO4 (eps about 100, 298 K,
   ligand HSO4-).
   - Compute the exchange dG for Mg, Zn, Cu, Ca with the four letters.
   - Use cluster-continuum (explicit solvent molecules) wherever ion charges change.
4. Feed the new dG values into nova/translation/processive.py (it reads readout JSONs) for reader speed and
   error per solvent.

Deliverable: nova/readout2/RESULTS.md with tables, plus which metal/solvent pairs give a fast, accurate reader
(ideal window at 240 K: dG(right letter) between −50 and −21 kJ/mol, ddG ≥ 18).
If time remains: trace metals (Ni, Co, Mn, V, Mo, W) in NH3.

---------------------------------------------------------------------------------------------------
## Prompt for container 4: acid switch and energy currency (BRANCH = ws4-switch)

[Common header above, with BRANCH = ws4-switch, yourdir = nova/switch2]

Workstream 4: control switches and energy.

Background:
- In NH3, protonating a metal-bound letter costs +67 to +96 kJ/mol, so an acid switch fails there
  (nova/inorganic/protonation.py, cluster-continuum).
- A cell could hold a small acid side-phase instead.
- Separately, by an estimate following England's minimum-heat bound for self-replication, each backbone link
  needs a driving force of about 10–30 kJ/mol beyond its formation energy.

Tasks:
1. Acid switch in side-phases. With cluster-continuum (the protonation.py method, explicit solvent molecules
   around each ion), compute protonation of the letters (acetate, MeS-, imidazole, HS-) and of metal-bound
   letters in:
   - liquid H2S (200 K, eps 9.3)
   - HF (273 K, eps 84)
   - concentrated H2SO4 (298 K, eps about 100)
   Question: in which phase can protonation switch metal binding on and off with |dG| < 20 kJ/mol?
2. Energy currency in NH3. Use nova/translation/linkchem.py: add reactions to a copy in nova/switch2/; it
   computes dG for any SMILES reaction list. Compute dG for candidate activated monomers that could drive link
   formation:
   - B–N dehydrocoupling variants
   - P–N anhydrides / pyrophosphoramidates
   - imidoyl / N-sulfonyl activated species
   - S–S / polysulfide exchange
   - Cu(II) → Cu(I) coupled steps
   Find which give a −25 to −60 kJ/mol driving step that is still kinetically stable (check the best 2 with
   nova/acn/ts_opt.py in your own copy).

Deliverable: nova/switch2/RESULTS.md with the phase × letter protonation table, the energy-currency ranking, and
a recommended switch and currency.
If time remains: a liquid-CO2 carbamate switch (CO2 + amine letter ⇌ carbamate) as a non-proton switch.

---------------------------------------------------------------------------------------------------
## Prompt for container 5: cryogens, CO2, sulfur, molten salts (BRANCH = ws5-cryo)

[Common header above, with BRANCH = ws5-cryo, yourdir = nova/cryo5]

Workstream 5: can the nova chemistry work in the "exotic" solvents?

Background:
- The MIT group's (Seager/Petkowski/Bains) firmest rejection of cryosolvents is solubility: Si compounds
  dissolve at ppt to ppm in liquid N2. It was never tested for inorganic backbones or metal complexes.
- Bains also wants solvent density close to biopolymer density.

Tasks:
1. Solubility estimates:
   - Solvation free energy (gas → solvent) by IEF-PCM plus a dispersion/cavity estimate, or better by explicit
     GFN-FF solvent boxes with MD free-energy perturbation if affordable.
   - Solutes: monomers and 4-mers of each backbone (build with nova/foldscreen/foldscreen.py build(); families
     phosphoramidate, aminoborane, phosphazene, thiazyl_phos, mixPA_BN_one) and the letters.
   - Solvents: liquid N2 (77 K), CH4 (111 K), C2H6 (184 K), liquid CO2 (220–300 K), liquid S8 (400 K),
     a low-melting molten salt.
   - Calibrate against one known experimental solubility per solvent (e.g. benzene or ethane in liquid CH4/N2
     at Titan conditions).
   - Report estimated mole-fraction solubility.
2. Explicit-solvent GFN-FF MD (xtb --md, periodic or large cluster, 100–300 solvent atoms) for a backbone 8-mer
   in liquid S8, a molten salt, liquid CO2 and liquid CH4. Measure:
   - Does it stay intact?
   - Does it stay solvated or aggregate (Rg, contacts)?
   - Do the letters change its shape?
3. Density check: estimated polymer density vs solvent density (Bains criterion); sedimentation-vs-diffusion
   Péclet number for 1 µm cells.

Deliverable: nova/cryo5/RESULTS.md with a solubility table, MD outcomes, and a verdict per solvent, phrased as
"works / fails / unknown".
If time remains: mixed solvents (NH3–CH4, NH3–N2 at Titan-like conditions), which by the owner's rules may each
do different jobs.
