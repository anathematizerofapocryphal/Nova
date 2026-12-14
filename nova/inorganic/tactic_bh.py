"""Basin-hopping global search for the soft-anchor tacticity reader (replaces plain random embedding,
which was not converged: two seeds disagreed by >10 kJ/mol).

Same physics as tactic_mmff.run_case (MMFF94, sites fixed, N-site spring K in 2.0-2.2 A, wall at y = 1.2 A).
Search: best of NEMB embeddings, then NBH steps: rotate 1-3 random backbone/side torsions by U(-120,120) deg,
minimise, Metropolis accept at T_BH = 3 kcal/mol; keep global minimum. Two independent runs per case (seeds)
give a convergence check. Templates by interior characters: cc (cccc), hh (hhhh), hc (chch), ch (cchh).
Usage: python tactic_bh.py SEED
"""
import json, os, sys, itertools, time
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms as MT
from rdkit.Chem import rdForceFieldHelpers as FF
from tactic_read import template_xyz, stereo_smiles

R_MN, WALL, K, KCAL = 2.1, 1.2, 10.0, 4.184
LIN = float(os.environ.get("TACT_LIN", "0"))   # RDKit angle restraint constant, kcal/mol/deg^2 (0.005 ~ 16 kcal/mol/rad^2), site-N-C 165-180 deg
MODE = os.environ.get("TACT_MODE", "every")   # every: 4-mer, every unit on every layer; alt: 5-mer, units 0,2,4 on layers 0,2,4
NEMB, NBH, T_BH = 30, 250, 3.0
TEMPL = {"cc": "cccc", "hh": "hhhh", "hc": "chch", "ch": "cchh"}


def minimise(m, mp, cid, sites, nitA):
    nat = m.GetNumAtoms(); X = m.GetConformer(cid).GetPositions()
    ff = FF.MMFFGetMoleculeForceField(m, mp, confId=cid)
    si = [ff.AddExtraPoint(*map(float, p), True) - 1 for p in sites]
    wi = [ff.AddExtraPoint(float(X[k, 0]), -1000.0, float(X[k, 2]), True) - 1 for k in range(nat)]
    ff.Initialize()
    for a, s in zip(nitA, si): ff.MMFFAddDistanceConstraint(a, s, False, R_MN - 0.1, R_MN + 0.1, K)
    if LIN > 0:
        for a, s in zip(nitA, si):
            c = [n.GetIdx() for n in m.GetAtomWithIdx(a).GetNeighbors()][0]
            ff.MMFFAddAngleConstraint(s, a, c, False, 165.0, 180.0, LIN)
    for k, w in zip(range(nat), wi): ff.MMFFAddDistanceConstraint(k, w, False, 1000.0 + WALL, 1e7, 50.0)
    ff.Initialize(); ff.Minimize(maxIts=8000)
    Y = np.array(ff.Positions()).reshape(-1, 3)[:nat]
    conf = m.GetConformer(cid)
    for k, p in enumerate(Y): conf.SetAtomPosition(k, p.tolist())
    return ff.CalcEnergy()


def place(m, cid, T, nitA):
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
    if X[:, 1].min() < WALL: X[:, 1] += WALL - X[:, 1].min() + 0.2
    conf = m.GetConformer(cid)
    for k, p in enumerate(X): conf.SetAtomPosition(k, p.tolist())


def torsions(m):
    patt = Chem.MolFromSmarts("[!$([NH])&!#1]-&!@[!#1]")
    out = []
    for b in m.GetBonds():
        if b.GetBondType() != Chem.BondType.SINGLE or b.IsInRing(): continue
        i, j = b.GetBeginAtom(), b.GetEndAtom()
        if i.GetDegree() < 2 or j.GetDegree() < 2: continue
        if "N" in (i.GetSymbol(), j.GetSymbol()): continue
        a = [n.GetIdx() for n in i.GetNeighbors() if n.GetIdx() != j.GetIdx() and n.GetSymbol() != "H"]
        d = [n.GetIdx() for n in j.GetNeighbors() if n.GetIdx() != i.GetIdx() and n.GetSymbol() != "H"]
        if a and d: out.append((a[0], i.GetIdx(), j.GetIdx(), d[0]))
    return out


def search(dyads, tmpl, seed):
    rng = np.random.default_rng(seed)
    m = Chem.AddHs(Chem.MolFromSmiles(stereo_smiles(dyads)))
    nitAll = [a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() == "N"]
    if MODE == "alt":
        nitA = [nitAll[u] for u in (0, 2, 4)]; sites = template_xyz(tmpl)[[0, 2, 4]]
    else:
        nitA = nitAll; sites = template_xyz(tmpl)
    T = sites + np.array([0, R_MN, 0])
    mp = FF.MMFFGetMoleculeProperties(m)
    cids = list(AllChem.EmbedMultipleConfs(m, numConfs=NEMB, randomSeed=1000 + seed))
    E = []
    for c in cids:
        place(m, c, T, nitA); E.append(minimise(m, mp, c, sites, nitA))
    cur = cids[int(np.argmin(E))]; Ecur = min(E); Ebest = Ecur
    work = m.GetConformer(cur); tors = torsions(m)
    keep = Chem.Conformer(work)
    for step in range(NBH):
        trial = Chem.Conformer(keep)
        tid = m.AddConformer(trial, assignId=True)
        conf = m.GetConformer(tid)
        for t in rng.choice(len(tors), size=rng.integers(1, 4), replace=False):
            a, b, c, d = tors[t]
            try:
                MT.SetDihedralDeg(conf, a, b, c, d, MT.GetDihedralDeg(conf, a, b, c, d) + rng.uniform(-120, 120))
            except Exception:
                pass
        Xc = conf.GetPositions()
        if Xc[:, 1].min() < WALL:
            Xc[:, 1] += WALL - Xc[:, 1].min() + 0.2
            for k, p in enumerate(Xc): conf.SetAtomPosition(k, p.tolist())
        Et = minimise(m, mp, tid, sites, nitA)
        if Et < Ecur or rng.random() < np.exp(-(Et - Ecur) / T_BH):
            keep = Chem.Conformer(m.GetConformer(tid)); Ecur = Et
        Ebest = min(Ebest, Et)
        m.RemoveConformer(tid)
    return Ebest * KCAL


if __name__ == "__main__":
    seed = int(sys.argv[1])
    tag = f"bh_{MODE}_K{K:g}" + (f"_lin{LIN:g}" if LIN > 0 else "")
    fn = f"tactic/{tag}_s{seed}.json"
    out = json.load(open(fn)) if os.path.exists(fn) else {}
    if MODE == "alt":
        templ = {x: "c" + x + "c" for x in ("".join(p) for p in itertools.product("ch", repeat=3))}
        dys = ["".join(p) for p in itertools.product("mr", repeat=4)]
    else:
        templ = TEMPL; dys = ["".join(p) for p in itertools.product("mr", repeat=3)]
    for key, tm in templ.items():
        for d in dys:
            k = f"{key}:{d}"
            if k in out: continue
            t0 = time.time(); out[k] = search(d, tm, seed)
            json.dump(out, open(fn, "w"), indent=1)
        Es = {d: out[f"{key}:{d}"] for d in dys}; e0 = min(Es.values())
        srt = sorted(Es, key=Es.get)
        print(f"BH {tag} seed {seed} {key}: best {srt[0]} gap {Es[srt[1]]-e0:.1f} kJ/mol; order {srt[:4]}", flush=True)
    print("DONE", flush=True)
