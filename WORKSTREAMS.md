# Nova project: shared brief for all simulation containers (14 Dec 2026)

Read this whole file once (it is short), then work only on YOUR workstream. Every other workstream belongs to
another container: do not run those calculations, so nothing overlaps.

## 1. The project in one paragraph
We are designing a non-water analogue of transcription and translation. An information store directs
synthesis of a versatile "nova protein" (catalysis, structure, motion, self-copying), inside a "nova cell"
that is copied at division. The main solvent so far is liquid NH3 at about 240 K. H2S and SO2 are minor or
role phases. Candidate backbones are inorganic: phosphoramidate (P–N), aminoborane (B–N), phosphazene (P=N),
sulfamide/thiazyl (S–N), and mixtures of these. Letters are side groups: a = isobutyl, p = cyanomethyl,
b = imidazolylmethyl, s = mercaptomethyl. The code is read by metal ions (Cu/Mg) that bind letters with
different strengths.

## 2. Standing rules from the project owner (these override everything, including papers)
- Do not assume a backbone, a linear chain, H-bond letters or amide chains. Polarity and H-bonds are not special.
- Water only in trace amounts, never as the main solvent.
- Do not discard a solvent unless you are sure it cannot work, especially inorganic or poorly studied ones.
  Different solvents may do different jobs.
- Replication only has to beat planetary or climatic change, so slow is fine.
- Minor and trace elements count.
- Original reasoning and new simulations are wanted where no literature exists. Be honest about method limits.
- Report negative results plainly. One example: the 8-mer fold screen turned out to carry no sequence signal
  (see nova/foldscreen/FINDINGS.md, 13–14 Dec).

## 3. Shared methods (already coded; reuse them, don't rewrite)
- Setup: `bash setup.sh` from the repo root. It creates `/home/user/nova` (symlink), xtb 6.7.1 and a Python venv
  at the paths the scripts expect. Activate first:
  `. /tmp/claude-0/s/494505667444/scratchpad/venv/bin/activate; export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1; ulimit -s unlimited`
- Geometry and thermal corrections: GFN2-xTB (or GFN-FF for big systems), RRHO at the working temperature.
- Energies, reaction thermodynamics (solvolysis/run.py, translation/linkchem.py): B3LYP-D3BJ/def2-TZVP gas plus
  IEF-PCM solvation from def2-SVP (PySCF), 1 M standard state, solvent as pure liquid.
- Metal binding (inorganic/readout.py): M06-2X/def2-TZVP plus PCM(eps 22.4) on GFN2 geometries, RRHO at 240 K.
- Proton transfer (inorganic/protonation.py): cluster-continuum with explicit solvent molecules. Bare PCM gave
  errors of about 55 kJ/mol for NH4+.
- Barriers (acn/ts_opt.py + acn/barrier.py): reactant and product complexes, xTB restrained scan, then a
  geomeTRIC DFT TS optimisation (B3LYP-D3BJ/def2-SVP + PCM) with Hessians to confirm one imaginary mode, then a
  TZVP single point. Kind `subst:<SMARTS with :1 = attacked atom, :2 = leaving atom>` does backbone-link
  solvolysis (added 14 Dec).
- Folds (foldscreen/foldscreen.py): GFN-FF + ALPB basin hopping. Known flaw: not converged; see FINDINGS.md.
  foldscreen/ens.py compares Boltzmann-weighted contact ensembles.
- Use every core: run one single-threaded process per core (OMP_NUM_THREADS=1), and check `uptime` load is about
  equal to `nproc`. Save results incrementally (one JSON per task) so a restart loses little. All scripts skip
  finished tasks on rerun.

## 4. Key results so far (context; full detail in HANDOFF.md)
- NH3 link thermodynamics (kJ/mol, 1 M). Ammonolysis: B–N +15, phosphoramidate P–N +12, phosphazene P–N +59,
  sulfamide S–N +13. All are uphill, so the links are thermodynamically stable in NH3. Barriers are unknown
  (being computed in container 0).
- Readout (dG for exchanging NH3 for a letter, 240 K): Cu prefers thiolate (−52); Mg prefers carboxylate (−47).
  A Cu/Mg reader gives 1e-10 to 1e-7 errors per letter but is slow: about 3 years per 100-mer at 240 K.
- Protonating a bound letter with NH4+ costs +67 to +96 kJ/mol, so an acid switch fails in NH3.
- Cell design rules: CELL_GUIDELINES.md. MIT (Seager/Petkowski/Bains) notes: lit/MIT_solvents.md. Their case
  against NH3 rests on planetary rarity plus an untested bond-breaking (ammonolysis) argument; their firmest
  rejection is cryosolvent solubility.

## 5. Workstreams (one per container)
| # | Container | Topic | Owns directory |
|---|-----------|-------|----------------|
| 0 | original | NH3 ammonolysis barriers of B–N, P–N (phosphoramidate, phosphazene), S–N links, NH3-relay and NH4+-catalysed; plus the old foldscreen queue | acn/, foldscreen/ (old queue) |
| 1 | new | Fold control with a converged sampler (CREST/metadynamics): do letters determine the fold, at what length, in which solvent? | fold2/ |
| 2 | new | Link survival across solvents (thermodynamics + key barriers): conc. H2SO4, HF, H2S, SO2, liquid CO2, HCN, formamide, N2H4 | solv2/ |
| 3 | new | Metal readout: finish Fe and Cu(II) in NH3; Cu(I)/Cu(II) redox switch; readout in other solvents (H2S, SO2, HF, H2SO4) | inorganic/ (readout*) and readout2/ |
| 4 | new | Acid switch in acid side-phases (H2S, HF, conc. H2SO4) by cluster-continuum; energy currency: activated monomers and the England dissipation floor | switch2/ |
| 5 | new | Cryogens (N2, CH4, C2H6), liquid CO2, liquid sulfur, molten salts: solubility of backbones/letters, density, explicit-solvent GFN-FF MD | cryo5/ |

No workstream reruns another's systems. If yours needs another's number, read it from the repo or note it as a
dependency; do not compute it.

## 6. Token and compute economy (all agents)
- Spend tokens sparingly; let compute do the work.
- Never print large files. Use `tail`, `grep` or `head -n 20`.
- Don't read code you don't need. Each workstream section names its scripts.
- Write a script once, launch it in the background on all cores, then check briefly (one short command) every
  1–2 h. Don't poll in loops. Don't narrate.
- No web browsing unless a specific number is missing and decisive.
- Memory limit: about 16 GB per container (4 vCPU, about 30 GB disk). The kernel kills processes that exceed it,
  and the platform may end the session ("out of disk, memory or time"). Rules:
  - Run at most 3 PySCF/DFT processes at once.
  - Set PYSCF_MAX_MEMORY=3000 (MB).
  - Use the 4th core for xTB/CREST work.
  - Delete scratch/work directories after each task.
  - Never pip-install large extras.
  - Check `free -g` after launching.
- Keep the container alive while jobs run: hold a long-running command (e.g. `sleep 6000` in a background task)
  if your platform stops idle containers. After any restart, rerun the launch command (it resumes).

## 7. Reporting
- Work on git branch `ws<N>-<topic>` (e.g. `ws2-solvents`).
- Commit and push results (JSON and logs under your directory, no scratch/work dirs over ~5 MB) every few hours
  and at the end.
- Keep `<yourdir>/RESULTS.md` current. For each calculation give: what, method, numbers in a table, caveats, and
  what it means for the nova cell. Write it so a different model with no context can use it.
- Never commit secrets or personal data.
