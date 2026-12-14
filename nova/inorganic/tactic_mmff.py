"""Soft-anchor version of the tacticity reader (MMFF94, many conformers).

Surface atoms of successive layers on a prism face sit at template_xyz(seq) (zigzag for h, staircase for c).
Each anchored nitrile N is held near (site + 2.1 A along the surface normal) by a flat-bottom harmonic
restraint: free within R0 = 0.25 A, then k = K kcal/mol/A^2 (coordination bonds bend easily: K ~ 5-20).
Surface = repulsive wall: atoms kept above y = 0.8 A by restraint-free check (conformers that cross are discarded).
For each template and stereosequence: E_min over NCONF constrained embeddings. Selectivity at T from E_min.
Modes: 'every' (one anchored monomer per layer) and 'alt' (every other monomer anchored, on every other layer).
Usage: python tactic_mmff.py MODE K
"""
import json, os, sys, itertools, time
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem import rdForceFieldHelpers as FF
from tactic_read import template_xyz, stereo_smiles

R_MN, NCONF, WALL = 2.1, 40, 1.2
KCAL = 4.184


def run_case(dyads, tmpl_pts, anchored_units, K, seed0=0, return_geom=False):
    """sites = surface atoms (fixed extra points) at tmpl_pts (y = 0 plane); each anchored nitrile N is held at
    2.0-2.2 A from its site by a flat-bottom spring K (kcal/mol/A^2), with free bending; every atom is kept at
    y > WALL by a flat-bottom wall. Returns min total MMFF energy (kJ/mol) over NCONF conformers."""
    m = Chem.AddHs(Chem.MolFromSmiles(stereo_smiles(dyads)))
    nit = [a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() == "N"]
    nitA = [nit[u] for u in anchored_units]
    T = tmpl_pts + np.array([0, R_MN, 0])           # ideal N positions for the initial placement
    cids = AllChem.EmbedMultipleConfs(m, numConfs=NCONF, randomSeed=seed0)
    mp = FF.MMFFGetMoleculeProperties(m)
    nat = m.GetNumAtoms(); best = None
    for cid in cids:
        X = m.GetConformer(cid).GetPositions(); P = X[nitA]; pc, tc = P.mean(0), T.mean(0)
        U, S, Vt = np.linalg.svd((P - pc).T @ (T - tc)); dd = np.sign(np.linalg.det(Vt.T @ U.T))
        R = Vt.T @ np.diag([1, 1, dd]) @ U.T; X = (R @ (X - pc).T).T + tc
        ax = np.linalg.svd(T - tc)[2][0]; bestX, bm = X, -1e9
        for ang in np.linspace(0, 2 * np.pi, 24, endpoint=False):
            c_, s_ = np.cos(ang), np.sin(ang)
            vx = np.array([[0, -ax[2], ax[1]], [ax[2], 0, -ax[0]], [-ax[1], ax[0], 0]])
            Xr = ((np.eye(3) + s_ * vx + (1 - c_) * vx @ vx) @ (X - tc).T).T + tc
            if Xr[:, 1].min() > bm: bm, bestX = Xr[:, 1].min(), Xr
        X = bestX
        if X[:, 1].min() < WALL:                      # lift the whole chain clear of the surface to start
            X[:, 1] += WALL - X[:, 1].min() + 0.2
        conf = m.GetConformer(cid)
        for k, p in enumerate(X): conf.SetAtomPosition(k, p.tolist())
        ff = FF.MMFFGetMoleculeForceField(m, mp, confId=cid)
        site_idx = [ff.AddExtraPoint(*map(float, p), True) - 1 for p in tmpl_pts]
        wall_idx = [ff.AddExtraPoint(float(X[k, 0]), -1000.0, float(X[k, 2]), True) - 1 for k in range(nat)]
        ff.Initialize()
        for a, si in zip(nitA, site_idx):
            ff.MMFFAddDistanceConstraint(a, si, False, R_MN - 0.1, R_MN + 0.1, K)
        for k, wi in zip(range(nat), wall_idx):
            ff.MMFFAddDistanceConstraint(k, wi, False, 1000.0 + WALL, 1e7, 50.0)
        ff.Initialize(); ff.Minimize(maxIts=6000)
        E = ff.CalcEnergy()
        if best is None or E < best[0]:
            best = (E, np.array(ff.Positions()).reshape(-1, 3)[:nat])
    if best is None: return None
    return (best[0] * KCAL, best[1]) if return_geom else best[0] * KCAL


def main(mode, K, nconf=40, seed0=0):
    global NCONF
    NCONF = nconf
    T_K = 240.0; RT = 8.314e-3 * T_K
    if mode == "every":
        nmono, templates = 4, ["cccc", "hhhh", "chch", "hcch", "cchh"]
        anch = list(range(4))
        pts = lambda s: template_xyz(s)
    else:
        nmono, templates = 7, ["ccccccc", "hhhhhhh", "chchchc", "cchhcch"]
        anch = [0, 2, 4, 6]
        pts = lambda s: template_xyz(s)[[0, 2, 4, 6]]
    dys = ["".join(p) for p in itertools.product("mr", repeat=nmono - 1)]
    out = {}
    fn = f"tactic/mmff_{mode}_K{K}_n{nconf}_s{seed0}.json"
    if os.path.exists(fn): out = json.load(open(fn))
    for t in templates:
        if t in out: continue
        t0 = time.time(); E = {}
        for d in dys:
            E[d] = run_case(d, pts(t), anch, K, seed0=seed0)
        ok = {d: e for d, e in E.items() if e is not None}
        emin = min(ok.values())
        w = {d: np.exp(-(e - emin) / RT) for d, e in ok.items()}; Z = sum(w.values())
        P = {d: w[d] / Z for d in w}
        top = sorted(ok, key=ok.get)[:4]
        out[t] = dict(E={d: (None if e is None else e - emin) for d, e in E.items()}, P=P, top=top,
                      gap_kJ=sorted(ok.values())[1] - emin if len(ok) > 1 else None)
        json.dump(out, open(fn, "w"), indent=1)
        print(f"{mode} K={K} {t}: best {top[0]} gap {out[t]['gap_kJ']:.1f} kJ/mol; P(best)={P[top[0]]:.2f}; next {top[1:]} [{time.time()-t0:.0f}s]", flush=True)
    print("DONE", flush=True)


if __name__ == "__main__":
    main(sys.argv[1], float(sys.argv[2]), int(sys.argv[3]) if len(sys.argv) > 3 else 40, int(sys.argv[4]) if len(sys.argv) > 4 else 0)
