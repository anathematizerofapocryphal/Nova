"""Simple multi-worker job queue: each line of a jobs file is 'ENV=.. ENV=.. FAM NSEQ L SEED SOLV'.
A worker claims a job by creating claims/<n> (atomic mkdir) and runs it, appending output to logs/<n>.log.
Usage: python queue.py JOBSFILE   (start one per free core; new lines appended to the file are picked up)"""
import os, sys, subprocess, time
HERE = os.path.dirname(os.path.abspath(__file__))
jf = sys.argv[1]
os.makedirs(os.path.join(HERE, "claims"), exist_ok=True); os.makedirs(os.path.join(HERE, "logs"), exist_ok=True)
while True:
    lines = [l.strip() for l in open(jf) if l.strip() and not l.startswith("#")]
    got = None
    for n, l in enumerate(lines):
        key = f"{os.path.basename(jf)}.{n}"
        try: os.mkdir(os.path.join(HERE, "claims", key)); got = (key, l); break
        except FileExistsError: continue
    if got is None: print("queue empty", flush=True); break
    key, l = got
    toks = l.split(); env = dict(os.environ)
    while toks and "=" in toks[0]: k, v = toks.pop(0).split("=", 1); env[k] = v
    t0 = time.time()
    with open(os.path.join(HERE, "logs", key + ".log"), "w") as f:
        f.write(l + "\n"); f.flush()
        subprocess.run([sys.executable, os.path.join(HERE, "foldscreen.py")] + toks, cwd=HERE, env=env, stdout=f, stderr=subprocess.STDOUT)
    print(f"{key} done {time.time()-t0:.0f}s: {l}", flush=True)
