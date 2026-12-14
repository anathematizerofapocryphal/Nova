# Nova protein project: progress state (updated 2026-12-09 ~16:10 UTC)

## Done
- Link-survival screen: 18 links x 7 solvents (solvolysis/), DFT B3LYP-D3BJ/TZVP + PCM. TZVP-PCM basis check 94/224 (paused).
- H-bond code screen (codes/hbond.py): apolar liquids strongest (-28 to -41 kJ/mol per contact), NH3 -11.
- Dative codes + functional benchmark (codes/NOTES_dative.md): B3LYP underbinds 12-25; M06-2X reference; dead in NH3.
- Ligand-field redox lock (ligandfield/): binary alphabet only (Cr(III), Co(III)).
- Titan shape letters (titan/): weak (gaps 0.1-1.7 kJ/mol) except cyanoacetylene self-pairing.
- Non-H-bond letters (nonhb/): CT and sigma-hole pairs strong but one donor/acceptor axis -> binary per contact; SO2 xTB artefact.
- Autocatalytic network search (acn/): 47 cores (g4h9), all amidine/guanidine-carried; 11 thermodynamically good.
- DFT TS barriers (acn/ts/, B3LYP-D3BJ/SVP+PCM TS, TZVP SP, 240 K): NH3+HCN 129, NH3+cyanamide 132,
  formamidine+HCN 139 (carried route loses), NH3+cyanoacetylene 169 rejected (wrong mechanism).
- Solvent ranking and polarity/H-bond rethink: screen/rethink_polarity_hbond.md (T-scaled windows table).

- Heredity without pairing, Simulation 1 (heredity/FINDINGS.md): vertical stacking gives limited heredity only;
  real xTB contacts fail (universal binders); read-length limit ~3 sites (~3-4 bits/read); T scales out.
- Inorganic I2, 2D cation-pattern genes (heredity/pattern_copy.py): frustrated triangular lattice copies ~0.34 bits/site
  robustly; needs T_growth < ~T_c/7 (FINDINGS.md).
- Cationic relays (NH4+, amidinium) rejected: the product template was ill-defined (acn/NOTES.md); 176 kJ/mol is an artefact.

## Done today (inorganic + kinetics)
- Polytype genes (inorganic/FINDINGS_polytype.md): screw dislocations copy stacking sequences at >= 0.999/layer
  inside a window bounded by terrace nucleation (top edge ~ J^2); real crystals are deep inside it. Flat crystals: 0.5.
- Polytype phenotype: SiC band model (40 meV rms); 11.3 bits stored -> 5.4 bits expressed; energy-harvest selection
  picks plain 3C (erases information).
- Reader test: realistic end-on nitrile anchors read 0.03-0.05 of 3 bits -> flexible readers cannot read crystals.
- copy_model (heredity/FINDINGS.md Sim 2): like-with-like = complementary; ~1 RT/site, 8-site codewords -> kbits.
- Kinetics (acn/NOTES.md): HCN+NH3 relay 129 kJ/mol; amidine relay 137 (no autocatalysis); aminoacrylonitrile
  imine + NH3 151; formamidine+cyanamide 148. Cold NH3 too slow -> warm pressurised NH3 or catalysts.
- Solvent rerank: screen/solvent_rerank_2.md.

## CHECKPOINT 2 (9 Dec ~21:30 UTC): metal-ligand readout, partial (inorganic/READOUT_NOTES.md)
dG for replacing one NH3 by L (M06-2X/def2-TZVP, PCM eps 22.4, xTB RRHO, 240 K), kJ/mol:
  Zn2+: acetate -46 (CN change), MeS- -74, imidazole +3.   Cu+: acetate -5, MeS- -52, imidazole -1, H2O +44.
  Na+: acetate 0, MeS- -13 (ion pair), H2O -7.
-> soft Cu+ separates thiolate from carboxylate by ~47 kJ, Zn2+ by ~28, Na+ by ~13: a metal-ion pattern can be
   READ by S/O/N side groups (and vice versa) with many RT of discrimination at 240 K. Imidazole ~ NH3 (no contrast
   in NH3 solvent: the solvent itself is the competing N donor). Fe(II) UKS too slow (6 h, stopped); Mg/Al/Ca rows
   still running (readout.py 1 2, readout_rev.py).

## Running (restarted after a container restart, 10 Dec ~00:30 UTC; all state on disk survived)
- inorganic/readout_prio.py x2 (claims readout/claim_*; Mg/Al/Ca contrasts first, then MeNH2/CN-/Cl-). Fe deferred.
- foldscreen/queue.py x2 on foldscreen/jobsA.txt (79+ jobs: stage A 18 backbones x 2 solvents; cyclo/star3/Zn-ion
  variants; coordZn/coordCu chains (letters = bridging ligands); FS_REP=1 replicates). Results foldscreen/res/.
- Findings so far: foldscreen/FINDINGS.md (fold score + display score; aminoborane best scaffold+display).
- translation/linkchem.py (lead-backbone joining chemistry in NH3) + template_fidelity.py; notes translation/NOTES.md.
- Ready, not started: foldscreen/site_md.py RESFILE T (site rigidity MD, ~2 min/sequence) - run when a core frees.
- Promised to user: test of separate short pieces held by metal ions vs one continuous chain (backbone worth).
- 10 Dec 00:15 FIX: GFN-FF caches its bond list (gfnff_topo) per work dir and reused it on reruns -> urea 'no converged
  start'. foldscreen.clear_topo() now clears it per sequence (and per run with free ions). Ion runs had not started.
  Urea acetonitrile requeued at the end of jobsA.txt (resumes the 3 missing sequences).
- translation/processive.py (00:55): processive local reader with the DFT dG -> Cu/Mg works (1e-7..1e-10 errors,
  100-mer in 3 yr / 8 d / 3 h at 240/270/300 K); Al and Zn fail (sticky). NOTES.md 1d, architecture 1e.
- Chain (scratchpad/chain_sw.sh): after linkchem dft -> linkchem report -> inorganic/readout_switch.py (protonated
  letters MeSH/AcOH, NH4+, Cu(II) redox switch). If the container restarts: rerun that chain by hand.

## Backup
Artifact "Nova project backup" slug 3d5ac56e-4152-4c68-85b9-b77e487d0f16; rebuild with python3 backup_build.py,
publish backup_files.json (patch mode).

## Next = FOLDSCREEN (user direction 9 Dec ~20:45: search for BETTER protein analogues, not polish the lead)
- Metric (foldscreen.py): per sequence, basin-hopping global minimum; contact map (backbone, |i-j|>=3, 6 A);
  gap to lowest different fold; Boltzmann population of the global fold among unique minima (240/300 K);
  per family: distinct folds, mean contact-map distance between sequences. Potential energy only (no
  conformational entropy) -> overstates foldedness for every family; use for RANKING only.
- Stage B: top families with metal ions (FS_IONS="Zn+2:2"), replicate seeds (FS_REP=1) for convergence,
  L=12, more sequences. Stage C: non-linear (branched, cyclic, cluster-cored) and coordination polymers.
- Then: functional alphabet, switching, abiotic supply for the winners; link storage windows.
- Doc update (Claude Doc "Nova protein project: checkpoint 1").

## Restart recipe (if the container restarts again)
1. foldscreen: remove claims/<key> whose key has no "<key> done" line in logs/worker*.out, then start
   `python queue.py jobsA.txt` x2 (per-sequence results are saved, so interrupted jobs resume).
2. inorganic: remove readout/claim_<job> without readout/<job>.json, then `python readout_prio.py` x2.
3. translation: `python linkchem.py dft && python linkchem.py report` (per-species cache).
Always: venv at scratchpad/venv, `ulimit -s unlimited`, OMP_NUM_THREADS=1.
