"""Helper DFT process: fills missing finite-difference Hessian gradients of running TS jobs from the last row
backwards, into the same checkpoint files ts_opt.fd_hess reads (atomic replace, so a race is harmless).
Usage: python hesshelp.py NAME [...]  (exits when every NAME has ts/NAME.json)"""
import os, sys, glob, time
import numpy as np
names = sys.argv[1:]; sys.argv = ["tsrun.py"]; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tsrun
B = tsrun.B; T = tsrun.setup("x")
B.CHARGE = 0; h = 1.0e-3
while True:
    todo = [n for n in names if not os.path.exists(os.path.join(T.OUT, n + ".json"))]
    if not todo: break
    did = False
    for n in todo:
        B.EPS_NH3 = 1.6 if tsrun.SOLV.get(n) == "CO2" else 22.4
        for d in sorted(glob.glob(os.path.join(B.HERE, "work_tsopt", n, "fdh_*"))):
            x0f = os.path.join(d, "x0.npy")
            if not os.path.exists(x0f): continue
            if ".stale" in d: continue
            x0 = np.load(x0f); syms, _, _ = B.read_xyz(os.path.join(os.path.dirname(d), "ts_guess.xyz"))
            for i in reversed(range(x0.size)):
                stop = False
                for sgn, t in ((1, "p"), (-1, "m")):
                    f = os.path.join(d, f"{i:03d}{t}.npy")
                    if os.path.exists(f): continue
                    if os.path.exists(os.path.join(d, f"{i - 1:03d}m.npy")): stop = True; break   # met the main job
                    x = x0.copy(); x[i] += sgn * h
                    mf = T._mf(syms, x.reshape(-1, 3)); mf.kernel(); gr = mf.nuc_grad_method().kernel()
                    if not os.path.exists(x0f) or not np.array_equal(np.load(x0f), x0): stop = True; break   # geometry changed
                    tmp = f[:-4] + ".h.npy"; np.save(tmp, gr); os.replace(tmp, f); did = True
                    print(f"help {n} {os.path.basename(d)}: {i}{t}", flush=True)
                if stop: break
    if not did: time.sleep(600)
