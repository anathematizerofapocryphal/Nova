"""queue5 runner (C9): one detached process that keeps 4 cores busy until the Sun 20 Dec reset.
Jobs run in value order (no backfill past a job that is ready but does not fit). Each job is resumable.
A failed job is retried once, then skipped and logged. More than 3 failures in a row, disk > 90 % or an empty queue
writes ~/WAKE (one line) and launching pauses until ~/WAKE is deleted (queue empty: the runner exits).
Cores used by the older s8md.py workers (queue4) are counted. Pushes every 30 min. Log: runner.log, runs/<job>.log"""
import os, sys, time, shutil, subprocess, threading
HERE = os.path.dirname(os.path.abspath(__file__)); RUNS = os.path.join(HERE, "runs"); os.makedirs(RUNS, exist_ok=True)
WAKE = os.path.expanduser("~/WAKE"); NCORE = 4
VENV = ". /tmp/claude-0/s/494505667444/scratchpad/venv/bin/activate"
J = []
def add(name, thr, cmd, need=(), after=(), env=""): J.append(dict(name=name, thr=thr, cmd=cmd, need=list(need), after=list(after), env=env))
ORDER = ["B6_Me2NH_S8", "B7_Me2NH_S8_2amine", "B1_phosphazeneN_S8", "B5_MeSSrad_phosphazeneN", "B9_MeSSanion_phosphazeneP",
         "B3_phosphoramidateN_S8", "B4_MeSSrad_abstracts_HN", "B8_MeSSanion_phosphoramidateP", "B2_PMe3_S8_ref"]
add("md_screen_rest", 1, "python s8md.py run")   # last job of the 400 K screen (queue4 died in a reboot)
for r in ORDER: add(f"scan_{r}", 1, f"python ts.py scan {r}")
add("prep_P1let", 1, "python prep_sol.py P1let")
for r in ORDER:
    add(f"dftscan_{r}", 4, f"python ts.py dftscan {r}", need=[f"scan_{r}"])
    add(f"tsopt_{r}", 4, f"python ts.py tsopt {r}", need=[f"dftscan_{r}"])
    add(f"sp_{r}", 4, f"python ts.py sp {r}", need=[f"dftscan_{r}"], after=[f"tsopt_{r}"])
add("ts_table", 1, "python ts.py table", after=[f"sp_{r}" for r in ORDER])
def lead(tag, T, ps, seed):   # phosphoramidate 4-mer with the S8 letters in 12 S8, 4 threads, 0.5-ps checkpoints
    add(f"md_P1let_{tag}", 4, "python s8md.py run", need=["prep_P1let"],
        env=f"MD_SOLS=P1let MD_T={T} MD_NS8=12 MD_TAG=@{tag} MD_PIECE=0.5 MD_SEED={seed} MD_THREADS=4 MELT_PS={ps}")
lead("400K", 400, 20, 7); lead("500K", 500, 20, 7); lead("450K", 450, 20, 7)
for k in range(4):   # all nine small solutes at 500 K, 5 ps (four 1-thread workers share the jobs)
    add(f"md_small_500K_w{k}", 1, "python s8md.py run", env="MD_T=500 MD_TAG=@500K MD_SEED=7 MD_THREADS=1 MELT_PS=5")
lead("400K_s11", 400, 20, 11); lead("500K_s11", 500, 20, 11); lead("550K", 550, 20, 7); lead("400K_s13", 400, 20, 13)
add("summary", 1, "python summarize.py", after=[j["name"] for j in J])

def log(msg):
    with open(os.path.join(HERE, "runner.log"), "a") as f: f.write(time.strftime("%d %H:%M ") + msg + "\n")
def wake(msg):
    if not os.path.exists(WAKE): open(WAKE, "w").write(msg + "\n")
    log("WAKE: " + msg); subprocess.run(["bash", os.path.join(HERE, "push.sh")])
def mark(n, k): return os.path.join(RUNS, f"{n}.{k}")
def state(n):
    for k in ("done", "skip"):
        if os.path.exists(mark(n, k)): return k
    return None
def ext_md():
    r = subprocess.run(["pgrep", "-f", "s8md.py$"], capture_output=True, text=True)
    return len([p for p in r.stdout.split() if p.strip()])
def pusher():
    while True:
        time.sleep(1800); subprocess.run(["bash", os.path.join(HERE, "push.sh")], capture_output=True)

def main():
    if subprocess.run(["pgrep", "-f", "s8md.py"], capture_output=True).returncode != 0:   # no MD alive: stale claims
        for d in os.listdir(HERE):
            if d.startswith("claim_"): os.rmdir(os.path.join(HERE, d))
    threading.Thread(target=pusher, daemon=True).start()
    run = {}; fails_in_row = 0; log("runner start")
    while True:
        for n, (p, fh) in list(run.items()):
            rc = p.poll()
            if rc is None: continue
            fh.close(); del run[n]
            if rc == 0:
                open(mark(n, "done"), "w").write(time.strftime("%d %H:%M\n")); fails_in_row = 0; log(f"done {n}")
            else:
                a = int(open(mark(n, "att")).read()) + 1 if os.path.exists(mark(n, "att")) else 1
                open(mark(n, "att"), "w").write(str(a)); fails_in_row += 1; log(f"FAIL {n} rc={rc} attempt {a}")
                if a >= 2: open(mark(n, "skip"), "w").write("failed twice\n"); log(f"skip {n}")
                if fails_in_row > 3: wake(f"queue5: {fails_in_row} failures in a row, last {n} (see runs/{n}.log)")
        du = shutil.disk_usage(HERE)
        if du.used / du.total > 0.90 and not os.path.exists(WAKE): wake(f"queue5: disk {100 * du.used / du.total:.0f}% full")
        pending = [j for j in J if state(j["name"]) is None and j["name"] not in run]
        for j in pending:      # skip jobs whose prerequisites were skipped
            if any(state(x) == "skip" for x in j["need"]):
                open(mark(j["name"], "skip"), "w").write("prerequisite skipped\n"); log(f"skip {j['name']} (prerequisite)")
        pending = [j for j in pending if state(j["name"]) is None]
        if not pending and not run:
            wake("queue5: queue empty, all jobs finished (see runner.log)"); return
        if not os.path.exists(WAKE):
            free = NCORE - sum(next(x for x in J if x["name"] == n)["thr"] for n in run) - ext_md()
            for j in pending:
                if not all(state(x) == "done" for x in j["need"]) or not all(state(x) for x in j["after"]): continue
                if j["thr"] > free: break
                fh = open(os.path.join(RUNS, j["name"] + ".log"), "a")
                cmd = (f"cd {HERE}; {VENV}; ulimit -s unlimited; export OMP_NUM_THREADS={j['thr']} OMP_STACKSIZE=1G "
                       f"MKL_NUM_THREADS={j['thr']} {j['env']}; {j['cmd']}")
                run[j["name"]] = (subprocess.Popen(cmd, shell=True, stdout=fh, stderr=subprocess.STDOUT, start_new_session=True), fh)
                free -= j["thr"]; log(f"start {j['name']} ({j['thr']} thr)")
        time.sleep(20)

if __name__ == "__main__":
    main()
