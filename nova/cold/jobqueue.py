"""(Named jobqueue.py, not queue.py: that name shadowed the stdlib queue module and broke multiprocessing imports.)
One detached scheduler for everything left on the cold track (coordinator plan, 15 Dec: fill 4 cores until Sun 20 Dec).
Jobs run in list order when their deps are done and cores (4) and a memory budget (13 GB) allow. A failed job is
retried once (MP2 jobs with double memory), then skipped and logged. Every 15 min: summaries (dative_window,
lifetimes), commit, push. Writes ~/WAKE with one line when it needs a human/Claude: queue empty, >3 failures
in a row, disk >90%, or a crash of this script. State: cold/queue_state.json (done/failed); jobs are idempotent.
Run: setsid nohup python jobqueue.py > logs/queue.log 2>&1 &"""
import os, sys, json, time, shutil, subprocess, traceback
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
LOG = "/tmp/claude-0/s/460430090452/scratchpad/logs"; os.makedirs(LOG, exist_ok=True)
WAKE = os.path.expanduser("~/WAKE"); STATE = os.path.join(HERE, "queue_state.json")
PY = "/tmp/claude-0/s/494505667444/scratchpad/venv/bin/python"
CORES, MEM = 4, 13.6
EXTERNAL = {}                            # pid -> job; filled at start by adopt() with jobs a previous scheduler left running

J = []                                    # (name, argv, cores, memGB, deps)
def job(name, argv, mem=4.0, deps=()):
    J.append(dict(name=name, argv=argv, mem=mem, deps=list(deps)))

NEWMONO = ["Al2Me6", "THF", "THT", "OEt2", "SEt2", "dmap", "BCl3", "AlEt3", "GaEt3"]
A184 = ["THF-BH3", "THT-BH3", "SEt2-BH3", "py-BF3", "quin-BF3", "THF-BF3", "OEt2-BF3", "MeCN-BCl3", "OMe2-BCl3", "SMe2-BCl3",
        "py-AlMe3", "dmap-BMe3"]
A111 = ["THF-GaMe3", "THT-GaMe3", "THF-AlMe3", "THT-AlMe3", "OEt2-AlMe3", "SEt2-GaMe3", "quin-GaMe3", "2pic-GaMe3", "dmap-BEt3",
        "NMe3-AlEt3", "NMe3-GaEt3", "THF-AlEt3", "PMe3-GaEt3"]
XWIN = [("PEt3-BMe3", "CH4_94"), ("py-BMe3", "CH4_94"), ("PMe3-BF3", "CH4_94"), ("OMe2-BF3", "N2_77"), ("SMe2-GaMe3", "N2_77"),
        ("SMe2-AlMe3", "N2_77"), ("py-BEt3", "CH4_111"), ("PMe3-BEt3", "CH4_111"), ("PEt3-GaMe3", "CH4_111"),
        ("MeCN-GaMe3", "N2_77"), ("OMe2-GaMe3", "N2_77")]
NEWM = set(NEWMONO)
job("exb_NEt3_x_NEt3-GaMe3", [PY, "exchange_bulky.py", "NEt3_x_NEt3-GaMe3"], 3.6)   # resumes from its .part file
for n in ["MeCN_x_MeCN-GaMe3@N2_77", "OMe2_x_OMe2-GaMe3@N2_77", "SMe2_x_SMe2-GaMe3@N2_77", "SMe2_x_SMe2-AlMe3@N2_77", "PMe3_x_PMe3-BF3@CH4_94",
          "NEt3_x_NEt3-GaMe3", "quin_x_quin-BMe3", "PEt3_x_PEt3-BMe3@CH4_94", "PMe3_x_PMe3-BEt3@CH4_111", "NMe3_x_NMe3-BMe3"]:
    job("tz_" + n, [PY, "hump_tz.py", n], 3.6)     # basis-set correction of every exchange scan: SVP was ~12-17 kJ/mol too low at Me2O-BF3
job("wake_tz", ["/bin/sh", "-c", "echo tz_ basis-set corrections finished: rewrite RESULTS 4/4c, tell coordinator > $HOME/WAKE"], 0.1, [j["name"] for j in J if j["name"].startswith("tz_")])
job("exc_task4", [PY, "exchange.py"], 3.2)                                          # NMe3/BMe3 TS (resumes), AlMe3, PMe3 pairs
job("hump_NMe3-BMe3", [PY, "hump_mp2.py"], 4.4)
job("hump_OMe2-BF3", [PY, "hump_mp2.py", "OMe2_x_OMe2-BF3@N2_77"], 3.0)   # smallest of the links that fail RESULTS 4c
#      # CP-MP2 check of the Me3N/BMe3 exchange hump
job("hump_MeCN-GaMe3", [PY, "hump_mp2.py", "MeCN_x_MeCN-GaMe3@N2_77"], 4.4)   # the one Ga link that might pass 4c
job("cmp_BMeF2", [PY, "dative_bulky.py", "BMeF2"], 3.2)      # chain-capable stand-in for BF3 (R-BF2)
for b in ["SMe2", "OMe2", "MeCN", "NMe3", "PMe3"]:
    job(f"cmp_{b}-BMeF2", [PY, "dative_bulky.py", f"{b}-BMeF2"], 3.2, ["cmp_BMeF2"]); job(f"mp2_{b}-BMeF2", [PY, "mp2_corr.py", f"{b}-BMeF2"], 3.2, [f"cmp_{b}-BMeF2"])
job("wake_BMeF2", ["/bin/sh", "-c", "echo MeBF2 adducts finished: update RESULTS 2, 4d, 5 > $HOME/WAKE"], 0.1, [f"mp2_{b}-BMeF2" for b in ["SMe2", "OMe2", "MeCN", "NMe3", "PMe3"]])
for p in ["NEt3-BMeF2", "NEt3-BEt3"]:                          # does a bulkier amine widen the letter spread of RESULTS 3b?
    job("cmp_" + p, [PY, "dative_bulky.py", p], 4.4); job("mp2_" + p, [PY, "mp2_corr.py", p], 4.4, ["cmp_" + p])
job("exb_NMe3-BMeF2@C2H6_184", [PY, "exchange_bulky.py", "--pair", "NMe3-BMeF2", "C2H6_184"], 3.6)
job("tz_NMe3_x_NMe3-BMeF2@C2H6_184", [PY, "hump_tz.py", "NMe3_x_NMe3-BMeF2@C2H6_184"], 3.6, ["exb_NMe3-BMeF2@C2H6_184"])
job("wake_NEt3", ["/bin/sh", "-c", "echo Et3N letter pairs and Me3N-BMeF2 exchange finished: run letters_ethane.py NEt3, update RESULTS 3b > $HOME/WAKE"], 0.1,
    ["mp2_NEt3-BMeF2", "mp2_NEt3-BEt3", "tz_NMe3_x_NMe3-BMeF2@C2H6_184"])
TUNE = ["PEt3-BEt3", "PEt3-BMeF2", "NMe2Et-BMeF2", "NMe2Et-BEt3", "NMeEt2-BMeF2", "NMeEt2-BEt3"]      # RESULTS 3b: tune amine and phosphine bulk
for m in ["NMe2Et", "NMeEt2"]:
    job("cmp_" + m, [PY, "dative_bulky.py", m], 3.0)
for p in TUNE:
    b = p.split("-")[0]; job("cmp_" + p, [PY, "dative_bulky.py", p], 4.4)
    job("mp2_" + p, [PY, "mp2_corr.py", p], 4.4, ["cmp_" + p] + (["cmp_" + b] if b[0] == "N" else []))
job("wake_tune", ["/bin/sh", "-c", "echo Amine and phosphine bulk series finished: run letters_ethane.py for each combination, update RESULTS 3b > $HOME/WAKE"], 0.1, ["mp2_" + p for p in TUNE])
for m in NEWMONO:
    job("cmp_" + m, [PY, "dative_bulky.py", m], 4.4)
def adduct_jobs(k):
    b, a = k.split("-", 1)
    job("cmp_" + k, [PY, "dative_bulky.py", k], 4.4, ["cmp_" + x for x in (a, b) if x in NEWM])
    job("mp2_" + k, [PY, "mp2_corr.py", k], 4.4, ["cmp_" + k])
xw = iter(XWIN)
for i, k in enumerate(A184 + A111):     # interleave: two adducts, then one exchange scan on an in-window link
    adduct_jobs(k)
    if i % 2 == 1:
        x = next(xw, None)
        if x:
            job("exb_%s@%s" % x, [PY, "exchange_bulky.py", "--pair", x[0], x[1]], 3.6)
for x in xw:
    job("exb_%s@%s" % x, [PY, "exchange_bulky.py", "--pair", x[0], x[1]], 3.6)
for k in range(3):
    job(f"fdh_help{k}", [PY, "fdh_help.py", os.path.join(HERE, "exchange/w_NMe3_x_NMe3-BMe3/fdh_guess"), str(k), "3"], 3.2)
    fd = os.path.join(HERE, "exchange/w_NMe3_x_NMe3-BMe3/fdh_final")      # same help for the final Hessian, once the search gets there
    job(f"fdh_final_help{k}", [PY, "fdh_help.py", fd, str(k), "3"], 3.2); J[-1]["need"] = os.path.join(fd, f"{k:03d}m.npy")
for j in J:
    if j["name"] == "exb_PEt3-GaMe3@CH4_111":
        j["mem"] = 7.6; j["deps"] = ["mp2_quin-GaMe3", "mp2_dmap-BEt3", "tz_PMe3_x_PMe3-BEt3@CH4_111", "fdh_help0", "fdh_help1", "fdh_help2"]   # OOM-killed at ~7 GB; run it once there is room, or it holds up the rest


def wake(msg):
    if not os.path.exists(WAKE):
        open(WAKE, "w").write(time.strftime("%m-%d %H:%M ") + msg + "\n")


def sh(cmd, t=900):
    try:
        return subprocess.run(cmd, shell=True, cwd=REPO, timeout=t, capture_output=True, text=True).returncode
    except Exception:
        return -1


def checkpoint():
    env = f"cd {HERE} && OMP_NUM_THREADS=1 {PY}"
    sh(f"{env} dative_window.py json > summary_dative.txt 2>&1; {env} lifetimes.py > /dev/null 2>&1; {env} base_ceiling.py > /dev/null 2>&1")
    sh("git add nova/cellmodels/dative/*.json nova/cold && git commit -qm 'cold: queue checkpoint' -m 'Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>\nClaude-Session: https://claude.ai/code/session_019c1vsnHDE3dyhJ7VL6pn1V' >/dev/null 2>&1; true")
    for i in range(4):
        if sh("git push -q origin ws7-cold", 300) == 0:
            break
        time.sleep(30 * 2 ** i)


def alive(pid):
    try:
        os.kill(pid, 0); return True
    except OSError:
        return False


def rss_gb(pid):
    try:
        return int(next(l for l in open(f"/proc/{pid}/status") if l.startswith("VmRSS")).split()[1]) / 1e6
    except Exception:
        return 0.0


def has_output(n):
    """dative_bulky/mp2_corr exit 0 when they skip a claimed species, so check the JSON is really there."""
    d = {"cmp_": "dative_bulky", "mp2_": "mp2corr"}.get(n[:4])
    return d is None or os.path.exists(os.path.join(HERE, d, n[4:] + ".json"))


def adopt():
    """Jobs still running from an earlier scheduler, matched by their command line."""
    byargv = {tuple(j["argv"]): j["name"] for j in J}
    for p in filter(str.isdigit, os.listdir("/proc")):
        try:
            a = tuple(open(f"/proc/{p}/cmdline").read().split("\0")[:-1])
        except OSError:
            continue
        if a in byargv:
            EXTERNAL[int(p)] = byargv[a]
    print("adopted", EXTERNAL, flush=True)


def clear_claim(n):
    """A killed job leaves its claim dir behind and every later try would skip; the scheduler is the only launcher."""
    d = {"cmp_": "dative_bulky", "mp2_": "mp2corr"}.get(n[:4])
    if d and os.path.isdir(os.path.join(HERE, d, "claim_" + n[4:])):
        os.rmdir(os.path.join(HERE, d, "claim_" + n[4:]))


def main():
    blocked = {}; idle = None
    adopt(); MEMOF = {j["name"]: j["mem"] for j in J}
    st = json.load(open(STATE)) if os.path.exists(STATE) else dict(done=[], failed=[])
    run, tries, streak, last_ck = {}, {}, 0, 0
    env = dict(os.environ, OMP_NUM_THREADS="1", PYSCF_MAX_MEMORY="2000")   # uncapped gradients peak at 3.6 GB and got OOM-killed
    while True:
        ext = [p for p in EXTERNAL if alive(p)]
        for n, (p, j, fh) in list(run.items()):
            rc = p.poll()
            if rc is None:
                continue
            fh.close(); del run[n]
            if rc == 0 and has_output(n):
                st["done"].append(n); streak = 0
            elif tries.get(n, 1) < 2:
                tries[n] = 2; J.insert(0, j)          # retry once, first in line
            else:
                st["failed"].append(n); streak += 1
            json.dump(st, open(STATE, "w"), indent=1)
        if streak > 3:
            wake(f"queue: {streak} failures in a row, last {st['failed'][-1]} (see {LOG}/q_*.log)"); streak = 0
        du = shutil.disk_usage(REPO)
        if du.used / du.total > 0.90 or du.free < 2e9:
            wake(f"queue: disk {100 * du.used / du.total:.0f}% full")
        fin = set(st["done"]) | set(st["failed"])
        J[:] = [j for j in J if j["name"] not in fin]
        cores = CORES - len(ext) - len(run); mem = MEM - sum(max(rss_gb(p), MEMOF.get(EXTERNAL[p], 4.4)) for p in ext) - sum(j["mem"] for _, j, _ in run.values())
        for j in list(J):
            if cores < 1:
                break
            if j["name"] in run or j["name"] in [EXTERNAL[p] for p in ext] or any(d not in fin for d in j["deps"]) or not os.path.exists(j.get("need", HERE)):
                continue
            m = j["mem"] * (2 if tries.get(j["name"], 1) == 2 and j["name"].startswith("mp2_") else 1)
            if m > mem and (run or ext or m > MEM):
                if time.time() - blocked.setdefault(j["name"], time.time()) > 5400:
                    break                               # passed over for 1.5 h: hold later jobs until this one fits
                continue                                # wait for memory (unless the box is idle)
            clear_claim(j["name"])
            e = dict(env, MP2MEM=str(int(m * 1000 * 0.75)))
            fh = open(os.path.join(LOG, f"q_{j['name']}.log"), "a")
            run[j["name"]] = (subprocess.Popen(j["argv"], cwd=HERE, env=e, stdout=fh, stderr=subprocess.STDOUT), j, fh)
            J.remove(j); cores -= 1; mem -= m
        if not J and not run and not ext:
            checkpoint(); wake("queue: empty, all jobs finished"); return
        if any(d in set(st["failed"]) for j in J for d in j["deps"]):   # deps failed: drop dependants
            for j in [j for j in J if any(d in set(st["failed"]) for d in j["deps"])]:
                J.remove(j); st["failed"].append(j["name"] + "(dep)")
        idle = (idle or time.time()) if cores >= 2 else None      # idle cores behind one long job: say so
        if idle and time.time() - idle > 1200:
            wake(f"queue: {cores} cores idle for 20 min, {len(J)} jobs left, failed: {st['failed']}"); idle = time.time() + 1e9
        if time.time() - last_ck > 900:
            checkpoint(); last_ck = time.time()
        time.sleep(30)


if __name__ == "__main__":
    try:
        main()
    except Exception:
        traceback.print_exc(); wake("queue.py crashed: " + traceback.format_exc().splitlines()[-1])
