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
