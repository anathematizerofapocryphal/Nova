# Container 8 handoff (branch ws8-fold-b)

What: Container 1's fold-control grid (nova/fold2), split off. Container 8 runs aminoborane and thiazyl_phos
(4 solvents x 4 sequences x 2 replicates, L=12 before L=20). Container 1 keeps mixPA_BN_one, phosphoramidate, peptide
and merges res2/*.json from this branch. pipe2.py is unchanged from ws1-fold (bbcd20f) so results stay comparable.

Resume in a fresh container:
1. Clone, `git checkout ws8-fold-b`, `bash setup.sh` (then `git status` shows setup.sh's symlinks; add them to .git/info/exclude).
2. CREST 3.0.2 (only CREGEN is used): unpack crest-gnu-12-ubuntu-latest.tar.xz into
   /tmp/claude-0/s/896897913777/scratchpad/crest/, then move crest/crest to crest/real/crest.
3. `cd nova/fold2; . /tmp/claude-0/s/494505667444/scratchpad/venv/bin/activate; export OMP_NUM_THREADS=1 OPENBLAS_CORETYPE=Haswell;
   ulimit -s unlimited; F2FAMS=aminoborane,thiazyl_phos nohup python run12_c8.py 4 >> pipe2_c8.log 2>&1 &` and `nohup ./pusher8.sh &`.
   It picks up from ck/<run>/state.json. A piece that was mid-MD when the container died is redone from its last checkpoint.
   run12_c8.py calls pipe2.run unchanged on the L=12 tasks only. L=20 is ON HOLD until Container 1 decides
   len_L20.txt across all five families and pushes it to ws1-fold; copy it here, then run `python pipe2.py 4`.
   Do not let gate2.py decide on this branch.
4. `python analyze.py 240 res2` gives the table (E, G, U weightings).

Caveats for any verdict: ALPB solvents are 298 K stand-ins, energies are GFN-FF, and a signal means "possible in
principle" for the backbone, not a prediction for a nova solvent.

## Status
- ~04:10 UTC 15 Dec: started, 64 L=12 runs queued, none finished.
- 04:12 UTC: switched to run12_c8.py (L=20 on hold). The 3 mixPA files in res2/ are Container 1's, not mine.
