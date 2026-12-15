# Container 5 handoff: how to resume

1. `bash setup.sh` in the repo root (xtb 6.7.1 + venv at the fixed scratchpad path), then
   `/tmp/claude-0/s/494505667444/scratchpad/venv/bin/pip install CoolProp` (needed only by analyze.py).
2. `git checkout ws5-cryo && cd nova/cryo5 && mkdir -p work && cp -r ckpt/. work/`: restores the restart
   files of the tasks that were running (MD pieces seg_k.rst/.trj/.json, packed boxes, cohesion frames).
3. Start `bash keeper.sh` as the one background task (run_in_background, timeout 7200000; relaunch when it ends). It relaunches `launch.sh` (all cores) whenever the queue is not
   running and pushes checkpoints every 30 min. Finished tasks have `res/<task>.json` and are skipped;
   SMD tasks resume per solvent from `res/smd_*.partial.json`.
4. When the queue is done: `python analyze.py` (writes tables.md), then finish RESULTS.md (solubility table,
   MD outcomes, reactivity, density/Peclet, works/fails/unknown per solvent).

Task order and status: see `run.log` and RESULTS.md. Not saved across machines: PySCF chkfiles (an
interrupted SCF restarts from scratch, about 10-30 min for a 4-mer) and xtb optimisations in progress.

## Engineered cold-liquid backbones (coordinator task, 15 Dec 11:20): decisions
- Queue: the new tasks (coh:ref x6, coh:eng x34, dim x90) go after rx and before the md seed-1 replicas. Reason: seed 1 only repeats seed 0, and this task was requested directly by the user.
- Designs (eng.py): methyl-capped 4-mers on 6 backbones x shells {SiMe3 (CH2SiMe3), fluoro (CH2CH2CF3, or OCH2CF3 on phosphazene), neopentyl}, at letter levels L4 (every unit has shell + letter) and L2 (2 letters, 2 shell/shell units; SiMe3 and fluoro only). Extra shells hypersilyl and C4F9-ethyl at L4 on siloxane and phosphazene. Intermediate letter fractions are interpolated linearly in E_coh and V between L4 and L2.
- Validation refs with known delta: C6F14, TMS, neopentane, PIB, PFPE, fluorosilicone. The literature search gave fluorosilicone 9.6 (cal/cm3)^0.5 = 19.6 MPa^0.5 (Gelest), i.e. fluorosilicone is NOT a low-delta shell.
- l12 from dimers: wB97M-V/def2-TZVP counterpoise on the best of 8 GFN2 dimer starts; l12 = 1 - e12/sqrt(e11 e22). Measured calibration points are scarce (two Haiku searches): CO2-CH4 PR kij 0.10 (Xu 2019), CO2-C2H6 0.126 (Xu 2019), N2-CO2 0.0015 (arXiv 0904.4795, vdW one-fluid), N2-CH4 0.031 (PC-SAFT, flagged). There is no measured data for fluoro/silyl groups with the cold solvents, so those l12 are DFT-only, calibrated on the four pairs above.
- 15 Dec 11:28: restarted the runner to pick up the new queue. A TERM'd xtb exits "cleanly", so a killed MD piece had been saved as complete with a short trajectory. md_segments now checks each piece's frame count on resume and when it saves, and drops short pieces. The two CO2 apbsapbs seed-0 runs restart from their last valid piece.
- Correction 12:15: the short CO2 apbsapbs pieces were xtb "MD is unstable, emergency exit" at 250 K, not the kill. md_segments now retries an unstable piece with the time step halved (down to 0.5 fs, hmass 1) and gives up after that. Both runs are retried when the runner next relaunches.
- 15 Dec 18:20: the smd tets failed with "No space left on device". Errored or killed PySCF runs had left 51 GB of DF scratch in /tmp. Fixes: TMPDIR=work/tmp (set in launch.sh); cleantmp.sh deletes scratch no process holds open, run at launch and every 15 min by keeper. An earlier OOM kill (11.7 GB RSS) came from SMD cavity matrices at ~100 atoms, so SMD on molecules over 40 atoms now uses lebedev_order 17 (110 points per atom) instead of 302. Runner restarted so the smd tets and aminoborane LiKNO3 runs retry.
- md aminoborane apbsapbs LiKNO3 seed 0: unstable in the first piece even at 0.5 fs (res/*.err kept as the outcome). Counted as 'fails/unknown' for molten salt, not retried again.
