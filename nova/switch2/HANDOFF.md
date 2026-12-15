# WS4 (switch2) handoff: how to resume on a fresh machine
1. `git clone https://github.com/anathematizerofapocryphal/Nova nova_repo && cd nova_repo && git checkout ws4-switch && bash setup.sh`
2. `cd nova/switch2 && (setsid nohup ./run.sh > /dev/null 2>&1 &)`. This starts 3 DFT workers and 1 xTB worker,
   with PYSCF_MAX_MEMORY=3000, and skips everything already finished.
3. Checkpoints are pushed every 30 min, so in-progress work resumes from them:
   - `chk/*.chk`: PySCF chkfiles, reread with init_guess='chk'.
   - `chk/*.part.json`: finished SCF energies.
   - `proton/*_w*/`: res.json per xTB start, s0.xyz, o.xtbopt.log.
   - `proton/*.prep.json`: the best xTB geometry.
4. Results go to `proton/*.json`, `cu/`, `edata/`. Then run `python acidswitch.py report`,
   `python energy.py report` and `python carbamate.py report`.
5. Still to do after the queues: ts_opt barriers for the 2 best currencies (use the checkpointed nova/acn/ts_opt.py
   from main, commit 7be06d7), then fill in RESULTS.md. Keep two 2-hour keep-awake background tasks running, offset by about 1 h.

- 15 Dec 04:35 (coordinator token rule): ONE keep-awake only (`sleep 7140; cd /home/user/nova_repo && git add nova/switch2 && git commit -qm checkpoint >/dev/null; git push -q origin ws4-switch`, bg, timeout 7200000). push_ckpt.sh runs detached: `(setsid nohup ./push_ckpt.sh >> logs/push.log 2>&1 &)`.
- 04:36: proton/*.json is gitignored and force-added by push_ckpt.sh, so each new result no longer triggers the stop hook (fewer wake-ups).
- 15 Dec 05:20: all queues done; RESULTS.md filled. Calibration failed -> relative scheme (DNA/PhNO2 + H0); H2SO4 judged unreliable. IM2/PP3 barriers running in tsopt/ (detached, auto-retry). Mg/H2SO4 species rerun (disk-full failure). Incident: my /tmp cleanup removed /tmp; venv rebuilt with setup.sh, /tmp/code-sign restored from /root/.claude/environment-manager. Never use find /tmp -name "tmp*" without -mindepth 1.
- 15 Dec 15:15: tsopt/hesshelp.py (3rd DFT process) fills the TS jobs' finite-difference Hessian rows from the end; relaunch it detached with the tsrun jobs after a restart.
