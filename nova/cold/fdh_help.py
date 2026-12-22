"""Usage: python fdh_help.py <fdh dir> <k> <n>   Fills in gradients of ts_opt.fd_hess from the LAST row backwards (helper k of n), so spare
cores shorten the Me3N/BMe3 starting Hessian. Same function, step and geometry (x0.npy) as the main search; own temp names; stops
3 rows short of the main search so the two never write the same file."""
import os, sys, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "acn"))
import json, ts_opt as T
d, k, n = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); h = 1.0e-3
s = json.load(open(os.path.join(os.path.dirname(d), "profile.json")))["syms"]; x0 = np.load(os.path.join(d, "x0.npy")); assert x0.size == 3 * len(s)
T.B.CHARGE = 0; T.B.EPS_NH3 = 1.433          # exchange.py overrides the module's NH3 default for this pair (liquid N2)
m0 = T._mf(s, x0.reshape(-1, 3)); m0.kernel(); dm0 = m0.make_rdm1()   # warm start, as in main's newer fd_hess
def grad(i, sg):
    x = x0.copy(); x[i] += sg * h; mf = T._mf(s, x.reshape(-1, 3)); mf.conv_tol_grad = 1e-6; mf.kernel(dm0)
    if not mf.converged: raise SystemExit(f"SCF not converged at row {i}")
    return mf.nuc_grad_method().kernel()
dev = np.abs(grad(k, 1) - np.load(os.path.join(d, f"{k:03d}p.npy"))).max(); print("check vs main search, max |dg| =", dev, flush=True)
if dev > 2e-6: raise SystemExit("does not reproduce the main search's gradient; nothing written")
for i in range(x0.size - 1 - k, -1, -n):
    main = next((r for r in range(x0.size) if not all(os.path.exists(os.path.join(d, f"{r:03d}{t}.npy")) for t in "pm")), x0.size)
    if i <= main + 3:
        break
    for sg, t in ((1, "p"), (-1, "m")):
        f = os.path.join(d, f"{i:03d}{t}.npy")
        if not os.path.exists(f):
            np.save(f + f".h{k}.npy", grad(i, sg)); os.replace(f + f".h{k}.npy", f); print(f, flush=True)
