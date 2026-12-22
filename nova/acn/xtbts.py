"""Settle a TS guess to a real first-order saddle in GFN2-xTB before the DFT search. Not a result: xTB energies are not barriers.
22 Dec: DFT searches started from guesses with several imaginary modes slid onto a proton shift on the product side (BN2, PA1).
Usage: python xtbts.py NAME START.xyz OUTDIR [alpb] [frame]   -> OUTDIR/xts.xyz, only if one mode AND it leads back to the reactants"""
import os, sys, re, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import barrier as B, ts_opt as T
from geometric.engine import Engine
from geometric.molecule import Molecule
from geometric.optimize import run_optimizer
from geometric.errors import GeomOptNotConvergedError
BOHR = 0.529177210903
name, src, wd = sys.argv[1:4]; wd = os.path.abspath(wd); os.makedirs(wd, exist_ok=True); frame = int(sys.argv[5]) if len(sys.argv) > 5 else -1
B.CHARGE = T.total_charge(name); B.SOLV = " --alpb acetonitrile" if "alpb" in sys.argv[4:5] else ""
syms, X, _ = B.read_xyz(src, frame); X = np.asarray(X)


class XTB(Engine):
    def calc_new(self, coords, dirname):
        Y = coords.reshape(-1, 3) * BOHR; B.write_xyz(os.path.join(wd, "g.xyz"), syms, Y); f = os.path.join(wd, "g.g.engrad")
        if os.path.exists(f): os.remove(f)
        B.xtb("g.xyz --grad --acc 0.1 --namespace g", wd)
        v = [float(l) for l in open(f) if l.strip() and not l.startswith("#") and len(l.split()) == 1]
        return {"energy": v[1], "gradient": np.array(v[2:2 + 3 * len(syms)])}


for r in range(6):      # fresh Hessian every 25 steps, so the search cannot run far on a stale direction
    H = T.xtb_hess(syms, X, wd); np.savetxt(os.path.join(wd, "h.txt"), H)
    m = Molecule(); m.elem = list(syms); m.xyzs = [X.copy()]; conv = True
    try: out = run_optimizer(customengine=XTB(m), input=os.path.join(wd, "opt.in"), prefix=os.path.join(wd, f"r{r}"), transition=True, hessian="file:" + os.path.join(wd, "h.txt"), maxiter=25, trust=0.05, tmax=0.1, check=0); X = out.xyzs[-1]
    except GeomOptNotConvergedError: conv = False; X = np.asarray(B.read_xyz(os.path.join(wd, f"r{r}_optim.xyz"))[1])
    H = T.xtb_hess(syms, X, wd); im = T.n_imag(syms, X, H); dh = T.downhill(name, syms, X, H, wd)
    try: pc = T.path_check(name, syms, X)
    except RuntimeError as e: pc = str(e)
    print(f"{os.path.basename(wd)} round {r} converged={conv} modes {im} {dh} {pc}", flush=True)
    if not dh["connects_reactant"]: print("LOST the reactants: stop"); break
    if conv:
        if im[0] == 1: B.write_xyz(os.path.join(wd, "xts.xyz"), syms, X); print("GOOD saddle:", wd)
        break
