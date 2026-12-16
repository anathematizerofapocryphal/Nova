"""Container 8 driver: pipe2.run (unchanged) on this container's tasks for one length (C8_L, default 12).
A task that failed twice (c8_fails.json) is skipped and logged as missing: one retry, no more.
usage: C8_L=12 python run_c8.py [ncpu]"""
import os, sys, json, time, multiprocessing as mp
import pipe2
from run import tag
FF = os.path.join(pipe2.HERE, "c8_fails.json")
if os.environ.get("C8_FIX"):   # fixed sampler (frame check) -> separate dirs res3/ ck3/ f2work8, own failure counts
    pipe2.FRAME_CHECK = True; pipe2.RES = os.path.join(pipe2.HERE, "res3"); pipe2.CK = os.path.join(pipe2.HERE, "ck3")
    pipe2.WORK = pipe2.WORK.replace("f2work2", "f2work8"); FF = os.path.join(pipe2.HERE, "c8_fails3.json")
def go(t):
    return pipe2.run(t)
if __name__ == "__main__":
    for d in (pipe2.RES, pipe2.CK, pipe2.WORK): os.makedirs(d, exist_ok=True)
    L = int(os.environ.get("C8_L", "12")); n = int(sys.argv[1]) if len(sys.argv) > 1 else os.cpu_count()
    fails = json.load(open(FF)) if os.path.exists(FF) else {}
    T = [t for t in pipe2.tasks() if t[1] == L and not os.path.exists(os.path.join(pipe2.RES, tag(*t) + ".json"))]
    skip = [t for t in T if fails.get(tag(*t), 0) >= 2]; T = [t for t in T if fails.get(tag(*t), 0) < 2]
    print(time.strftime("%H:%M"), f"run_c8 L={L}: {len(T)} tasks to run, {len(skip)} skipped as missing:",
          " ".join(tag(*t) for t in skip), flush=True)
    with mp.Pool(n) as p:
        for tg, s in p.imap_unordered(go, T, chunksize=1):
            if "fail" in s:
                fails = json.load(open(FF)) if os.path.exists(FF) else {}
                fails[tg] = fails.get(tg, 0) + 1; json.dump(fails, open(FF + ".tmp", "w"), indent=0); os.replace(FF + ".tmp", FF)
            print(time.strftime("%H:%M"), tg, s, flush=True)
