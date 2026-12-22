"""Is a running TS search still on the right path? xTB modes + downhill at its latest structure. Usage: python driftcheck.py NAME"""
import os, sys, re; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, barrier as B, ts_opt as T
n = sys.argv[1]; w = f"{B.HERE}/work_tsopt/{n}"; p = w + "/drift"; os.makedirs(p, exist_ok=True); B.CHARGE = T.total_charge(n)
B.SOLV = " --alpb acetonitrile" if B.REACTIONS[n][2].startswith(("sn2:", "elim:", "e2:", "h2:", "cyc:", "ret:", "frag:")) else ""
L = open(w + "/geomeTRIC_optim.xyz").read().split("\n"); k = int(L[0]); fr = [L[i:i + k + 2] for i in range(0, len(L) - k - 1, k + 2)]
E = [float(re.findall(r"-?\d+\.\d+", f[1])[0]) * 2625.5 for f in fr]; s = [l.split()[0] for l in fr[-1][2:]]; X = np.array([[float(x) for x in l.split()[1:4]] for l in fr[-1][2:]])
try: pc = T.path_check(n, s, X)
except RuntimeError as e: pc = str(e)
H = T.xtb_hess(s, X, p); print(n, len(fr), "steps, kJ/mol vs first:", [round(e - E[0], 1) for e in E[-8:]], pc, "modes", T.n_imag(s, X, H), T.downhill(n, s, X, H, p))
