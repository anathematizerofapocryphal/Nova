# Container 9 handoff: sulfur / S8 track (branch ws9-sulfur)

## START HERE (22 Dec 2026, 19:55 UTC; for the new coordinator)
**State:** nova/sulfur/runner.py works through queue5 on its own (log: runner.log; pushes every 30 min). A keep-awake subagent
with watchdog.py restarts it if it dies. No open question for the coordinator.

**Solid so far** (B3LYP-D3BJ/TZVP//GFN2, tables in nova/sulfur/SUMMARY.md)
- P(III) letters and B-H are sulfurised downhill (-70 to -114 kJ/mol at 400 K). Polysulfide links are too weak
  (MeSS-SSMe homolysis 81 against the 202 floor).
- Phosphoramidate is the lead: P-N insertion +68, N-H attack +101 (both uphill), chi 0.30 with S8 letters.
- Phosphazene fails on chi (2.56) and is downhill to P=S (-34).

**Kinetics: rough, still running** (updated 22 Dec 19:55 UTC). No true saddle has been located yet. dG# is taken at the highest point of
the lowest scanned path (B3LYP TZVP+PCM energy, GFN2 thermal terms), to compare with the 202 (400 K) / 253 (500 K) floor:

| reaction | dG# 400 K | dG# 500 K | note |
|---|---|---|---|
| B7: 2 Me2NH + S8 | 109 | 134 | TS search slid off |
| B6: Me2NH + S8 | 162 | 177 | still uphill at end of scan |
| B1: phosphazene N + S8 | 65 | 79 | N-S adduct only, still uphill at end; not the P=N cleavage step |
| B5: phosphazene N + MeSS radical | 143 | 159 | TS search slid off |
| B9: phosphazene P + MeSS anion | 226 | 241 | still uphill at end of scan |
| B3, B4, B8 (phosphoramidate), B2 (PMe3 reference) | - | - | B3 running, the rest queued |

- "Still uphill at end" means the barrier was not reached, so the number is not an upper bound.
- Secondary amines look too reactive on this evidence, but the ion pair is about +17 at 400 K, so the step may just reverse.
- The first B6/B7 run (ts/old_fwd/; B7 read 152) started from a scan artefact. Do not quote it.
- Per-reaction files: ts/<rxn>/result.json; the full table goes to ts/RESULTS.md at the end.

**Explicit-solvent sulfur runs: started, so the "never started" entry on the project list is wrong for sulfur.**
- Done: reactive GFN2 MD of 9 small solutes in explicit S8, 400 K, 5 ps each (res_md/). No bond broke or formed in any of them. This only
  excludes barriers below about 60-70 kJ/mol. Close S contacts at the end: phosphazene N 2.44 A, phosphoramidate O 2.24 A, thiazyl_phos O 2.40 A.
- Queued after the barriers: the phosphoramidate 4-mer with S8 letters in 12 S8, 20 ps each at 400, 450, 500 and 550 K with repeat seeds;
  and the 9 small solutes at 500 K.
- Not planned here: classical or long explicit-solvent runs for solubility, folding or real polysulfide melts. The molten-salt runs were never this track's.

**Copy-cycle windows for S8** (400 K: 129.0 / 201.7; 500 K: 162.2 / 253.1): nothing here tightens or contradicts them. This track
only compares against them and has not re-derived them. The over-extension worry applies to the solvation side:
- the S8 delta self-check reads 29.5 against 25.6 MPa^0.5, so chi rankings are usable but chi 0.30 against the 0.5 limit is not a
  safe margin (it becomes 1.31 with l12 = 0.02, which fails);
- barriers use a continuum with eps 3.5 and the reaction energies use ALPB(CS2); neither is a real S8 melt;
- the ionic amine clusters were poorly sampled (the 3-amine one lost its N-S bond).

**Folding (section 9.1):** nothing in this track has tested a held shape. Phosphoramidate N-H...O=P is the one directional contact
in the lead backbone; its strength in S8 has not been computed.
A buried core is not ruled out (C0's correction, 22 Dec). With the section 9.1 formula V*(d_group - d_S8)^2 and d_S8 = 25.6 at 400 K,
a 12-mer owing 72-120 kJ/mol needs, on paper:
- alkyl groups (delta about 16): 16-26 of 50 cm3/mol, or 8-13 of 100 cm3/mol;
- fluorocarbon groups (delta about 12.5, assumed): 8-14 of 50, or 4-7 of 100.
So it takes large or fluorinated groups, more than in ammonia. Rough budget only; nothing dropped from the queue because of it.

## Resume after a reset (older; for queue5 use the runner command further down)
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

## queue5 (from 15 Dec 22:42): runs unattended until the Sun 20 Dec 12:00 UTC reset
- Runner: `nova/sulfur/runner.py`, started detached with
  `cd nova/sulfur && nohup setsid python3 runner.py > runner.out 2>&1 < /dev/null &`.
  It is safe to restart: done jobs have runs/<job>.done, and every job resumes from its own files.
  The log is runner.log, with one log per job in runs/.
- Order:
  1. queue4 (explicit-S8 MD resume; its cores are counted).
  2. Barriers from ts.py: B6/B7 amine + S8 (ionic route); B1/B5/B9 phosphazene; B3/B4/B8 phosphoramidate; B2 PMe3 reference.
     Steps: GFN2 scan → SVP+PCM path → geomeTRIC TS → TZVP+PCM. Results go to ts/RESULTS.md.
  3. Lead MD: phosphoramidate 4-mer with S8 letters (sol_P1let, 88 atoms) in 12 S8, 4 threads, 0.5-ps checkpoints.
     Runs: 400, 500 and 450 K, then the 9 small solutes at 500 K, then seeds 11/13 at 400/500 K and a 550 K run.
- The runner writes ~/WAKE (one line) on an empty queue, more than 3 failures in a row, or disk over 90%,
  and stops launching until ~/WAKE is deleted.
- Keep-awake: a Haiku subagent loop (about 11 h per launch) that returns early if ~/WAKE exists. The user approved following the coordinator plan (15 Dec 22:5x). Earlier note, now superseded:
  my tool rules allow spawning agents only on the user's own request, and that request came relayed by the coordinator.
- Fixes this session:
  - PySCF overwrites a geomeTRIC `hessian="file:..."` with its own analytic Hessian, so ts.py passes `hess_data=` instead
    (tested on HCN→HNC).
  - Mapped H atoms need `SmilesParserParams.removeHs=False`.
  - s8md.py now takes env overrides (MD_SOLS, MD_T, MD_NS8, MD_TAG, MD_PIECE, MD_SEED, MD_THREADS)
    and exits 1 when run with the `run` argument after a failure.
- 16 Dec 10:34: the container rebooted at ~23:50 on 15 Dec and the runner died (about 10.5 h idle). Restarted it; md_screen_rest (thiazyl_phos, the last 400 K screen job) now leads the queue. The keep-awake loop now runs nova/sulfur/watchdog.py, which restarts runner.py if it is not running and returns early on ~/WAKE.
- 22 Dec 03:37: found the container freshly rebooted. The runner had died around 16 Dec 11:00, after the keep-awake subagent hit the weekly limit. Restarted the runner (md_screen_rest resumes at 1/5 ps) and resumed the keep-awake subagent.
- 22 Dec 15:00: ts.py fixed (envelope scans, drift stop, 25-step rounds instead of 6); B6/B7 dftscan, tsopt and sp markers cleared so the runner redoes them.
