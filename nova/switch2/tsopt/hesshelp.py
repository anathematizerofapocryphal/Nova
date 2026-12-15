"""Helper (3rd DFT process): fills missing finite-difference Hessian gradients of the running TS jobs from the
last row backwards, into the same checkpoint files ts_opt.fd_hess reads (atomic replace, so a race is harmless)."""
import os, sys, glob, time
import numpy as np
sys.argv = ["tsrun.py"]; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tsrun
B, T = tsrun.B, tsrun.ts_opt
B.CHARGE = 0
h = 1.0e-3
while len(glob.glob(os.path.join(T.OUT, "*_shuttle.json"))) < 2:
    did = False
    for d in sorted(glob.glob(os.path.join(B.HERE, "work_tsopt", "*", "fdh_*"))):
        x0f = os.path.join(d, "x0.npy")
        if not os.path.exists(x0f): continue
        x0 = np.load(x0f); n = x0.size
        syms, _, _ = B.read_xyz(os.path.join(os.path.dirname(d), "ts_guess.xyz"))
        for i in reversed(range(n)):
            for sgn, t in ((1, "p"), (-1, "m")):
                f = os.path.join(d, f"{i:03d}{t}.npy")
                if os.path.exists(f): continue
                if os.path.exists(os.path.join(d, f"{i - 1:03d}m.npy")): break   # met the main job
                x = x0.copy(); x[i] += sgn * h
                mf = T._mf(syms, x.reshape(-1, 3)); mf.kernel()
                gr = mf.nuc_grad_method().kernel()
                tmp = f[:-4] + ".h.npy"; np.save(tmp, gr); os.replace(tmp, f); did = True
                print(f"help {d}: {i}{t}", flush=True)
    if not did: time.sleep(600)
