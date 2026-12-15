"""REVIEW_14Dec fix 1 gate for pipe2.py: wait until no L=12 task is still active (work dir touched in the last 20 min),
then write len_L20.txt: x1 if every finished L=12 condition (res2/) is 'ambiguous', else x0.3."""
import os, sys, time, glob, fcntl
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
WORK = os.environ.get("F2WORK", "/tmp/claude-0/s/896897913777/scratchpad/f2work2")
fn = os.path.join(HERE, "len_L20.txt")
def active():
    now = time.time()
    return [d for d in glob.glob(os.path.join(WORK, "*_L12_*"))
            if max([os.path.getmtime(p) for p in glob.glob(d + "/**", recursive=True)] or [0]) > now - 1200]
with open(os.path.join(HERE, ".gate.lock"), "w") as lk:
    fcntl.flock(lk, fcntl.LOCK_EX)
    # 15 Dec: the decision covers all five families; container 8 (ws8-fold-b) runs two of them. Wait until its res2/
    # files are merged here and L12_all_done.txt has been written by hand (or len_L20.txt is set by hand).
    while not os.path.exists(fn) and (active() or not os.path.exists(os.path.join(HERE, "L12_all_done.txt"))):
        time.sleep(120)
    if not os.path.exists(fn):
        import analyze
        v = [r[6] for r in analyze.table(os.path.join(HERE, "res2")) if r[0][1] == 12 and r[6]]
        open(fn, "w").write("x1\n" if v and all(x == "ambiguous" for x in v) else "x0.3\n")
