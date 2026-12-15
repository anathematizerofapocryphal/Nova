# HANDOFF (ws6-barriers, Container 6)

Job: 8 NH3 link-decay barriers, `amm_{PA1,SA1,BN2,PN1}_{shuttle,NH4}`, via `nova/acn/ts_opt.py`. Taken over from Container 0.
Target: the decay barrier must be >= 103-118 kJ/mol in NH3 at 240 K (nova/cellmodels/RESULTS.md). B3LYP probably reads 10-20 kJ/mol low.

## How to resume on a fresh container
1. Clone the repo, `bash setup.sh`, then `git checkout ws6-barriers`.
2. Copy each `nova/acn/ckpt/<name>/` into `nova/acn/work_tsopt/<name>/` (work_tsopt is gitignored).
3. `. /tmp/claude-0/s/494505667444/scratchpad/venv/bin/activate; export OMP_NUM_THREADS=1 PYSCF_MAX_MEMORY=3000; ulimit -s unlimited`
4. `cd nova/acn && nohup python ts_opt.py <name> >> ts_<name>.log 2>&1 &` (one job per process, at most 4 at a time, under ~13 GB in total).

## Status (updated on each push)
- 04:12Z: PA1/SA1/BN2 shuttle resumed from ws0-ckpt (rows 13/75, 15/69, 14/84 of the guess Hessian). Each gradient takes about 2-5 min.
- PN1 shuttle and all 4 NH4 jobs have not started. ws0-ckpt had no checkpoints for them.
- Results: none yet. They will go in `nova/acn/ts/<name>.json`.
- 04:15Z: a detached `runner.sh` (copy in nova/acn/ckpt/ws6_scripts/) starts queued jobs when the 13 GB budget allows. It counts 3.5 GB per job (5.6 GB for PN1), keeps at most 4 running, runs sync.sh (checkpoint push) every 25 min, and writes START/RESULT/CRASH lines to events.log in the scratchpad. With three jobs running, the fourth stays queued until one finishes. On a new container, fix the paths in the scripts first.
- 10:06Z: guess Hessians are at BN2 56/84, PA1 52/75 and SA1 62/69 rows, about 7 rows/h each. Rough per-job estimate: guess Hessian plus TS search (each step about 4 min) plus a full final Hessian at the TS, about 25-30 h per job. With 3 running at a time, all 8 should take several days. Possible speed-up (not applied; it would change ts_opt.py): use the xTB Hessian or a reused guess Hessian in place of the DFT final one for the imaginary-mode check.
