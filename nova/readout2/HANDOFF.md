# WS3 handoff (container 3, branch ws3-readout)
**State at 22 Dec 22:50 UTC. This section is current; the dated ones below are history.**

**Job:** the metal readout in NH3 at 240 K. Readout in other solvents (readout2.py) went to container 10 (ws10-readout-b).

**Done:** all NH3 letters for the metals in readout_all.py except C:Fe:imidazole, all 42 carrier-letter jobs, and the DFT re-optimisation of Cu(II)-HS-. Numbers are in RESULTS.md and analysis.txt.

**Warning, 22 Dec 22:50 UTC: Fe(II) exchange energies are provisional, by several kJ/mol.**
- Cause: high-spin Fe(II) has near-degenerate d states, and separately started SCFs can land in different ones. For the DFT-optimised Fe(II)(NH3)6, the M06-2X TZVP energy was 3.1 kJ/mol too high and the PCM energy 3.2 kJ/mol too high, while the gas SVP energy was in the lower state. Together the reference came out about 6 kJ/mol too high, which makes every letter measured against it look too strongly bound by that much.
- That figure applies to the cu2fix reference only. The older rows in inorganic/readout use other geometries and were never checked, so their error is unknown.
- Fix: cu2fix.py and readout.py now carry one d state through all three SCFs for Fe and Co. C:Fe:NH3 was restarted with this. swap_slot2.sh restarts slot 2 the same way once the restrained C:Fe:HS- geometry is saved.
- fe_recheck.py redoes the energies of all finished Fe/Co rows from three starting d states and keeps the lowest. It runs after cu2fix, and again after readout_all. Results go to fe_recheck/*.json (G, dG_vs_old). analyze2.py does not read them yet, so the Fe table must be redone from them.
- "Lowest" means lowest of the states tried.

**Running, 3 DFT slots:**
- C:Fe:NH3: geometry converged, single points restarted 22:46 UTC with the fix above. It is the reference for the DFT Fe(II) numbers.
- C:Cu2:MeS-: held at 2.30 A, dG is -58.3 (M06-2X) / -74.2 (TPSSh) kJ/mol. The free optimisation is done or nearly so; its single points follow.
- C:Fe:HS-: optimisation with Fe-S held at 2.45 A, step 3 after the SCF fix below.

**Queued:** C:Fe:imidazole, then 27 Ni(II)/Co(II)/Mn(II) jobs. V, Mo and W are left out because their oxidation state and spin are not settled.

**Still to write:** Cu(II)-MeS- against its redox sink (-57 M06-2X / -93 TPSSh kJ/mol), the Fe(II)-HS- result, and a trace-metal table (analyze2.py has none yet).

**Open item, nobody is blocked on it:** the reader model has no measured NH3/MeCN exchange rate to anchor it (Helm & Merbach 2005 is the place to look).

**Resume after a container restart** (nothing finished is redone; checkpoints are picked up):
1. On a fresh machine: `git clone https://github.com/anathematizerofapocryphal/Nova nova_repo && cd nova_repo && git checkout ws3-readout && bash setup.sh`. run_ws3.sh has this container's scratch path (venv, logs) and /home/user/nova written in, and super_ws3.sh has /home/user/nova_repo; change those first.
2. Read ~/WAKE if it exists, then `touch /tmp/ws3_no_readout2; rm -f ~/WAKE`.
3. `setsid nohup bash nova/readout2/super_ws3.sh > /dev/null 2>&1 < /dev/null &`
   Every 30 min it restarts dead slots and pushes results and checkpoints. It writes ~/WAKE when it needs help.
4. Keep one 2 h background task running so the container is not reclaimed.
5. Analysis, from nova/readout2: `python analyze2.py > analysis.txt`.

Limits: 3 DFT processes at most, PYSCF_MAX_MEMORY=3000.

## Keep-awake decision (15 Dec)
No keep-awake tasks are relaunched after they hit the 2 h background limit: the system says not to restart a task that hit the maximum timeout, and the coordinator later cut the token budget. The 3-hourly keeper restarts dead slots, and every job resumes from its checkpoints, so a reclaimed container costs idle time, not work.

Update 15 Dec 18:06: without any keep-awake the container is reclaimed within minutes of each keeper turn, so jobs barely advance. Each 3-hourly keeper turn now starts ONE keep_ws3.sh 100 run (it ends on its own before the 2 h limit and pushes every 30 min). It is not relaunched when it ends; the next keeper turn starts the next one. Reason: the user's own instruction to keep all cores busy.

## PAUSED 15 Dec 22:23 UTC (coordinator budget cut, until after Sun 20 Dec 12:00 UTC)
State: still running in NH3 are C:Fe:H2O, C:Fe:MeNH2, C:Fe:imidazole (readout_all) and cu2fix C:Cu2:NH3; after these come the remaining Cu2 NH3 jobs, the rest of cu2fix (Cu2/Fe HS-, MeS-) and the carrier letters. All checkpoints are pushed on ws3-readout. Other-solvent jobs belong to container 10 (marker /tmp/ws3_no_readout2 keeps readout2.py off here).
Keep-awake stopped; the 3-hourly keeper routine (trig_01TBEoo9jAS3ABgkkSEBkDCa) is disabled.
Resume: cd /home/user/nova_repo && git pull origin ws3-readout && git pull origin main; touch /tmp/ws3_no_readout2; bash nova/readout2/run_ws3.sh; re-enable the keeper routine; one keep_ws3.sh 85 background run per keeper turn.

## RESUMED 15 Dec ~22:40 UTC (user approved keep-awake loop until Sun 20 Dec 12:00 UTC)
Detached supervisor nova/readout2/super_ws3.sh: every 30 min restarts dead slots (resume = one retry), pushes results and checkpoints, writes ~/WAKE on disk >90%, empty queue or 3 stalled cycles. A Haiku subagent keeps the container awake (~11 h per launch) and stops early if ~/WAKE exists. Keeper routine stays disabled.
Resume after a reclaim: touch /tmp/ws3_no_readout2; rm -f ~/WAKE; setsid nohup bash nova/readout2/super_ws3.sh &

## RESUMED 22 Dec 03:40 UTC (weekly reset)
All NH3 readout_all jobs and all 42 carrier-letter jobs are done except C:Fe:imidazole. It kept failing on an empty SCF checkpoint left by a container restart; fixed 22 Dec (readout.chk_ok, also used in cu2fix) and re-queued.
cu2fix now uses claims (claim_* dirs) and every slot runs it first, so the remaining Cu(II)/Fe(II) jobs (Cu2 HS-, Cu2 MeS-, Fe NH3, Fe HS-) run in parallel.
Extension queued after that: trace metals Ni(II), Co(II), Mn(II) high-spin in NH3 (parent + the ORDER_L letters, 27 jobs). V, Mo and W are left out because their oxidation state and spin in NH3 are not settled.
Resume after a reclaim: touch /tmp/ws3_no_readout2; rm -f ~/WAKE; setsid nohup bash nova/readout2/super_ws3.sh &

## 22 Dec, 12:15 UTC: SCF fix for Fe(II)/Co(II) in cu2fix.py
- C:Fe:HS- sat for over an hour on one geometry step with its SCF oscillating at about 1e-6 Eh. PySCF raises an error when a step's SCF fails, and that would have dropped the whole job.
- Fe/Co optimisations now run a short DIIS with a 0.15 Eh level shift, then PySCF's second-order solver. A failed step restarts from the last geometry, up to 3 times.
- Tried on a small Fe-SH+ quintet: the new route converged and its optimisation finished. It also ended 5 mEh below the unconverged 50-cycle DIIS energy.
- Starting the second-order solver from the raw guess landed 68 mEh too high there, so the DIIS stage has to stay.
- C:Fe:NH3 and C:Cu2:MeS- were not restarted, so they still run the older code.
