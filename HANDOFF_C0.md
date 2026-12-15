# Container 0 handoff (15 Dec 00:15 UTC)
Session may be ending (time limit). To resume in a new coordinator session:
- Barriers (acn/ts_opt.py, now checkpointed; commit 7be06d7): amm_PA1, SA1, BN2 were ~60-80% through their first DFT Hessian under the OLD uncheckpointed code, so they are lost with this machine. PN1 never started.
  Rerun all four with `python ts_opt.py amm_X_shuttle amm_X_NH4` (one per core; PN1 needs ~5.6 GB, run it with at most one other). Logs are in nova/acn/logs.
  Compare dG_act with the NH3 decay target of >= 103-118 kJ/mol (cellmodels/adapt.py).
- Cell models: nova/cellmodels (RESULTS.md has every result). Letter screen done; best NH3 set Me2S, MeOtBu, cyclopentyl, Me2NEt.
- Container 3 has the new letters queued (results in readout2/analysis.txt section 4).
- All containers were told to checkpoint every 15 min. Replies: C2, C3, C4 OK; C5 OK except auto-relaunch; C1 CREST runs (~4 h each) can't checkpoint, awaiting user decision.
- Keep a background task running at all times; containers that had none were reclaimed (see below).
