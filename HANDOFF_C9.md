# Container 9 handoff: sulfur / S8 track (branch ws9-sulfur)

## Resume after a reset
1. Clone, `bash setup.sh`, `git checkout ws9-sulfur`.
2. `cd nova/sulfur && nohup bash queue.sh >> queue.log 2>&1 & nohup bash pusher.sh >/dev/null 2>&1 &`
   Every step skips finished work: sref skips species whose calc_*K/<name>/xtb.out has a free energy, coh skips
   c5/res/coh_srx_*.json and resumes MD pieces from c5/ckpt, and DFT skips dft/<name>.json.
3. Keep one keep-awake: `sleep 7140; bash /home/user/nova/nova/sulfur/push.sh` (background, 2 h timeout).
4. Read SUMMARY.md, not the logs.

## What runs (queue.sh)
1. sref.py at 400 and 500 K: GFN2 ohess with ALPB(CS2) as a stand-in for S8. Covers S8 sulfurization of letters and
   backbone links, plus S-S/P-S/B-S homolysis (radical exchange route). Takes minutes.
2. In parallel:
   - c5/run_s.py with 2 procs: Container 5's coh protocol, unchanged, on 5 S-rich 4-mers (disulfide, tetrasulfide,
     thiophosphonate, thioborane, thiazyl S(R)=N), with S8 letters (CH2OtBu, CH2NMe2, CH2SCN, iBu). Then
     c5/analyze_s.py produces delta_srich.md (proportional fit; it reproduces C5's 18.9-24.1 for the old backbones).
   - dft.py with 2 threads: B3LYP-D3BJ/def2-TZVP single points on every sref species. This gives dft_rxn.json.
3. summarize.py produces SUMMARY.md, then push.
4. queue2.sh (round 3, coordinator 04:42): the ionic amine route, amine + S8 -> ammonium polysulfide (zwitterion
   Me3N+-S8-, the [R2NH2+][R2N-S8-] ion pair, and the ion pair solvated by one more amine), all as GFN2 clusters
   in ALPB. It waits for queue.sh, then reruns dft.py, which picks up only the new species. Has its own push loop.
   Resume: `nohup bash queue2.sh >> queue.log 2>&1 &` (queue.sh first if it has not finished).
   All reaction dG now use a 1 M standard state, which matters for associations (about -11.6 kJ/mol per lost molecule at 400 K).

## Decisions (made without asking, with reasons)
- Pushing to ws9-sulfur only. This follows the user's instruction to take the coordinator's brief, together with
  the user's request to clone the repo. Nothing goes to main.
- Task 1 (melt) not taken over yet. The work dirs (state.json, last.xyz, mdrestart) are not on ws0-melt (work*/ is
  gitignored), so resuming them here would mean restarting from 0 ps. C0's workers keep running unless C0 pushes
  the dirs with `git add -f`.
- Thermodynamics first. The copy-cycle G_dec floor (202 kJ/mol at 400 K) is so high that any channel that is
  downhill and has a known fast or moderate barrier fails, so barrier calculations are only needed for borderline
  cases. Homolysis free energies bound the radical exchange barrier for S-rich backbones from above.
- No SMD in S8 (outside SMD's range, REVIEW item 2). ALPB(CS2) is used only for small solvation shifts in
  reaction energies.
- Task 1 dropped: C0 finishes the melt runs itself (message 04:42).
- Not yet done: explicit S8-cluster reactive MD (melt0.py framework). That waits until cores are free and is only
  a screen (barriers below about 60-70 kJ/mol).

## Pre-repo results (GFN2): see nova/sulfur/NOTES.md

- 10:43: pushes failed 09:35-10:31 because the P1 coh ckpt held 110 MB gfnff_topo files. Squashed the unpushed commits and added gfnff_topo to nova/sulfur/.gitignore; the push works again. The keep-awake hit the 2 h limit at ~10:40 and was not restarted; the detached jobs (queue3 S8 MD) keep running.

- 21:56: the container had died at ~10:44, after the keep-awake lapsed. The tools in /tmp survived. Removed the stale claim_* dirs and started queue4.sh (MD resume, 4 workers; about 33 ps-jobs left, roughly 2.5 h). The delta for P1/P2 had already finished: P1 22.9, chi 0.30 (passes); P2 17.9, chi 2.56 (fails). The S8 self-check reads 29.5 against 25.6 exp.
