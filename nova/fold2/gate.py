"""REVIEW_14Dec fix 1 gate, called by crest_gate.sh before every L=20 CREST run: wait until no L=12 CREST run is
live, then decide the L=20 MTD length once and store it in len_L20.txt: x1 if every finished L=12 condition is
'ambiguous', else the length L=12 used (x0.3). Prints the length."""
import os, sys, time, fcntl
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
def live_cwds():
    out = []
    for p in os.listdir("/proc"):
        if p.isdigit():
            try:
                if open(f"/proc/{p}/comm").read().strip() == "crest": out.append(os.readlink(f"/proc/{p}/cwd"))
            except OSError: pass
    return out
fn = os.path.join(HERE, "len_L20.txt")
with open(os.path.join(HERE, ".gate.lock"), "w") as lk:
    fcntl.flock(lk, fcntl.LOCK_EX)
    while not os.path.exists(fn) and any("_L12_" in d for d in live_cwds()): time.sleep(60)
    if not os.path.exists(fn):
        import analyze
        v = [r[6] for r in analyze.table(os.path.join(HERE, "res")) if r[0][1] == 12 and r[6]]
        open(fn, "w").write("x1\n" if v and all(x == "ambiguous" for x in v) else sys.argv[1] + "\n")
print(open(fn).read().strip())
