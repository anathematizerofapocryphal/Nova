"""Is NH3 on P of PA1 (5-coordinate, acid nearby) a real minimum? Free B3LYP-D3BJ/def2-SVP + PCM(NH3) minimisation from an xTB scan end point.
usage: adduct_dft.py OH|O   (OH: NH4+ has given its proton to P=O; O: it has not)"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import numpy as np, ts_opt as T, barrier as B
from pyscf.geomopt.geometric_solver import kernel
v = sys.argv[1]; w = f"{B.HERE}/work_tsopt/pa1acid_adduct"; B.CHARGE = 1; last = f"{w}/last_{v}.xyz"
sy, X, _ = B.read_xyz(last if os.path.exists(last) else f"{w}/start_{v}.xyz"); P = sy.index("P"); N = 0; k = [0]
def cb(env):
    m = env.get("mol")
    if m is None: return
    Y = m.atom_coords(unit="Angstrom"); B.write_xyz(last, sy, Y); k[0] += 1; print(f"step {k[0]} E {env.get('energy')} P-N(attacker) {np.linalg.norm(Y[N]-Y[P]):.2f}", flush=True)
print(v, "start P-N", round(float(np.linalg.norm(X[N] - X[P])), 2), flush=True)
ok, m = kernel(T._mf(sy, np.asarray(X) / 0.52917721092), maxsteps=60, callback=cb, prefix=f"{w}/g_{v}")
Y = m.atom_coords(unit="Angstrom"); print("DONE converged", ok, "final P-N", round(float(np.linalg.norm(Y[N] - Y[P])), 2), flush=True)
