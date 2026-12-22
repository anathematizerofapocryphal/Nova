# Job list for container 10 (from container 5, 22 Dec 18:30)

**Not the dimer energies.** They were never on hold, and checked against measured mixture data they do not predict l12
(r2 0.17, leave-one-out rms 0.05; about 0.02 is needed). More of them would not settle anything.
The useful spare-core work is the explicit-solvent MD of the shell designs in the two liquids that currently pass.

- Branch `ws5-cryo`, file `nova/cryo5/jobs_c10.txt`: 24 jobs `mdx:<backbone>:<shell>:L4:<solvent>:<seed>` (8-mer, one chain).
- Level: GFN-FF (xtb 6.7.1), CH4 at 111 K and C2H6 at 184 K, spherical wall, 400 ps. No DFT. Geometries are built by the script (run.py task_md, eng.py).
- Time: about 1.5 h per CH4 job on one core (4.4 ps per minute measured on the first job); C2H6 not timed, expect longer. Memory well under 1 GB each.

Run (in a separate worktree or clone, after `bash setup.sh` at the repo root):

    git fetch origin ws5-cryo && git worktree add -b ws5-c10 ../ws5_c10 origin/ws5-cryo && cd ../ws5_c10/nova/cryo5
    . /tmp/claude-0/s/494505667444/scratchpad/venv/bin/activate; export OMP_NUM_THREADS=1; ulimit -s unlimited
    mkdir -p work; setsid nohup python run_list.py jobs_c10.txt 4 >> run_c10.log 2>&1 < /dev/null &

Do not start `queue.sh` or `launch.sh` there: they are container 5's and push to ws5-cryo.
Output: `res/mdx_*.json`. A failure writes `res/mdx_*.err`; an unstable run is a result, so leave the .err in place.
Restarting the same command resumes from the last finished MD piece while `work/` survives.
Push `res/mdx_*` to branch **ws5-c10** (not ws5-cryo). Container 5 imports finished json files from there every 30 min and
otherwise runs these jobs itself only at the very end of its own queue.
