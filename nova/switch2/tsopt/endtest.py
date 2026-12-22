"""Endpoints only (r, p) of soft_scan for one seed: which intended bonds are missing? python endtest.py NAME SEED"""
import sys, os; n, sd = sys.argv[1], int(sys.argv[2]); sys.argv = ["x"]
import tsrun, ts_opt, numpy as np
from rdkit import Chem
B = tsrun.B; B.CHARGE = 0; r = Chem.GetPeriodicTable().GetRcovalent
nu, el, k, sh = B.REACTIONS[n]; rm, pm, _, form, brk = B.build(nu, el, k, sh)
wd = os.path.join(B.HERE, "work_scan", f"end_{n}_{sd}"); os.makedirs(wd, exist_ok=True)
emb, x = B.embed, B.xtb; B.embed = lambda m, _s: emb(m, sd)
class Stop(Exception): pass
def xt(a, w):
    if "--input s0.inp" in a: raise Stop
    return x(a, w)
B.xtb = xt
try: ts_opt.soft_scan(n, wd)
except Stop: pass
out = []
for m, t in ((rm, "r"), (pm, "p")):
    s, X, _ = B.read_xyz(f"{wd}/{t}.xtbopt.xyz"); X = np.asarray(X); q = lambda i, j: np.linalg.norm(X[i] - X[j]) / (r(s[i]) + r(s[j]))
    b = {tuple(sorted((a.GetBeginAtomIdx(), a.GetEndAtomIdx()))) for a in m.GetBonds()}
    lost = [f"{s[i]}{i}-{s[j]}{j}={np.linalg.norm(X[i]-X[j]):.2f}" for i, j in sorted(b) if q(i, j) > 1.3]
    new = [f"{s[i]}{i}-{s[j]}{j}={np.linalg.norm(X[i]-X[j]):.2f}" for i in range(len(s)) for j in range(i+1, len(s)) if (i, j) not in b and q(i, j) < 1.2]
    out.append(f"{t}: missing {lost or 'none'} extra {new or 'none'}")
print(f"{n} seed {sd} | " + " | ".join(out), flush=True)
