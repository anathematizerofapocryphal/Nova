"""IM2 product-end diagnosis (xTB only): python prodtest.py SEED. Embeds the PRODUCT template itself and relaxes it freely,
and reports the attack angle N-S-N(imidazole) of the reactant complex from the same seed."""
import sys, os, re; sd = int(sys.argv[1]); sys.argv = ["x"]
import tsrun, numpy as np
from rdkit import Chem
T = tsrun.setup("x"); B = tsrun.B; B.CHARGE = 0; n = "IM2_MeNH2_shuttle"
nu, el, k, sh = B.REACTIONS[n]; rm, pm, _, form, brk = B.build(nu, el, k, sh)
wd = os.path.join(B.HERE, "work_scan", f"IM2_prod_{sd}"); os.makedirs(wd, exist_ok=True)
m = Chem.Mol(pm); Chem.SanitizeMol(m); s, X = B.embed(m, sd); B.write_xyz(wd + "/q0.xyz", s, X)
B.xtb("q0.xyz --opt --namespace q", wd); s, X, _ = B.read_xyz(wd + "/q.xtbopt.xyz"); X = np.asarray(X)
e = float(re.search(r"energy:\s*(-?\d+\.\d+)", open(wd + "/q.xtbopt.xyz").read()).group(1))
d = lambda i, j: np.linalg.norm(X[i] - X[j])
print(f"seed {sd}: product embedded directly: bonds ok {tsrun.bonds_ok(pm, X)}  E {e:.5f}  N1-S {d(1,9):.2f}  S-Nim {d(9,12):.2f}  N1-O {d(1,10):.2f}/{d(1,11):.2f}", flush=True)
