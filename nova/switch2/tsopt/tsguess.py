"""WS4: transition-state guesses without soft_scan (xTB only, about a minute each).
1. fragments placed as rigid bodies: Nu 2.1 A from X at a chosen Nu-X-L angle, relay NH3s H-bonded in a chain, no clashes;
2. short restrained xTB relaxation; 3. geomeTRIC TS search on the xTB surface (own Hessian);
4. accepted only with ONE imaginary mode whose two downhill relaxations give the intended reactant and product bonds.
Usage: python tsguess.py NAME ANGLE SEED -> work_guess/NAME_ANGLE_SEED/{ts.xyz,res.json}"""
import sys, os, re, json
import numpy as np
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation as Ro
from rdkit import Chem
from rdkit.Chem import AllChem
name, ang, seed = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]); sys.argv = ["x"]
import tsrun; tsrun.setup("x"); B = tsrun.B; B.CHARGE = 0
_x = B.xtb; B.xtb = lambda a, w, *_: _x(a + " --alpb acetonitrile", w)   # solvent proxy for liquid NH3
b2a = 0.52917721092; rc = Chem.GetPeriodicTable().GetRcovalent
nu, el, kind, sh = B.REACTIONS[name]; rm, pm, (N, X_), form, brk = B.build(nu, el, kind, sh)
L_ = [p for p in brk if X_ in p][0]; L_ = L_[0] if L_[1] == X_ else L_[1]
wd = os.path.join(B.HERE, "work_guess", f"{name}_{int(ang)}_{seed}"); os.makedirs(wd, exist_ok=True)
sy = [a.GetSymbol() for a in rm.GetAtoms()]; n = len(sy); rng = np.random.default_rng(seed)
def angle(X, a, b, c):
    u, w = X[a] - X[b], X[c] - X[b]; return np.degrees(np.arccos(np.clip(u @ w / np.linalg.norm(u) / np.linalg.norm(w), -1, 1)))
def place(mol, tgt, tag, ref=None):
    """Rigid fragments of mol (same atom order), target contacts tgt, no clashes; then free xTB relaxation."""
    frs = [list(f) for f in Chem.GetMolFrags(mol)]; Y = []; fid = np.zeros(n, int)
    for k, f in enumerate(frs):
        em = Chem.RWMol(mol)
        for i in sorted(set(range(n)) - set(f), reverse=True): em.RemoveAtom(i)
        em = em.GetMol(); Chem.SanitizeMol(em); AllChem.EmbedMolecule(em, randomSeed=seed + k); AllChem.UFFOptimizeMolecule(em)
        y = np.array(em.GetConformer().GetPositions()); Y.append(y - y.mean(0)); fid[f] = k
    ek = fid[X_]; mv = [k for k in range(len(frs)) if k != ek]
    I, J = np.triu_indices(n, 1); m = fid[I] != fid[J]; I, J = I[m], J[m]
    ex = {tuple(sorted(t[:2])) for t in tgt}; kp = np.array([tuple(sorted(p)) not in ex for p in zip(I, J)]); I, J = I[kp], J[kp]
    h = np.array(sy) == "H"; mind = np.where(h[I] & h[J], 2.0, np.where(h[I] | h[J], 2.3, 2.9))
    def geo(v):
        X = np.zeros((n, 3)); X[frs[ek]] = Y[ek]
        for q, k in enumerate(mv): X[frs[k]] = Ro.from_rotvec(v[6*q:6*q+3]).apply(Y[k]) + v[6*q+3:6*q+6]
        return X
    def pen(v):
        X = geo(v); e = sum(10 * (np.linalg.norm(X[i] - X[j]) - d) ** 2 for i, j, d in tgt)
        if tag == "r": e += (0.03 * (angle(X, N, X_, L_) - ang)) ** 2
        return e + 10 * (np.clip(mind - np.linalg.norm(X[I] - X[J], axis=1), 0, None) ** 2).sum()
    if ref is not None:      # product: each fragment superposed on the reactant's atoms, then only nudged apart
        R0, c0 = Ro.align_vectors(ref[frs[ek]] - ref[frs[ek]].mean(0), Y[ek])[0], ref[frs[ek]].mean(0)
        Y[ek] = R0.apply(Y[ek]) + c0; v0 = []
        for k in mv:
            c = ref[frs[k]].mean(0); v0.append(np.r_[Ro.align_vectors(ref[frs[k]] - c, Y[k])[0].as_rotvec(), c])
        v0 = np.concatenate(v0); pen0 = pen
        def pen(v): return pen0(v) + 0.3 * ((geo(v) - ref) ** 2).sum() / n * 3
        best = minimize(pen, v0, method="L-BFGS-B", options=dict(maxiter=300))
    else: best = min((minimize(pen, np.concatenate([np.r_[rng.normal(size=3) * 1.5, rng.normal(size=3) * 3.5] for _ in mv]), method="L-BFGS-B",
                         options=dict(maxiter=200)) for _ in range(8)), key=lambda r: r.fun)
    B.write_xyz(f"{wd}/{tag}0.xyz", sy, geo(best.x)); B.xtb(f"{tag}0.xyz --opt --namespace {tag}", wd)
    X = B.read_xyz(f"{wd}/{tag}.xtbopt.xyz")[1]; open(f"{wd}/{tag}.xyz", "w").write(open(f"{wd}/{tag}.xtbopt.xyz").read())
    return X, round(float(best.fun), 2)
rb = {tuple(sorted((a.GetBeginAtomIdx(), a.GetEndAtomIdx()))) for a in rm.GetBonds()}; bk = {tuple(sorted(p)) for p in brk}
Xr, fr_ = place(rm, [(N, X_, 3.0)] + [(i, j, 1.9) for i, j, _ in form[1:]], "r")
Xp, fp_ = place(pm, [(L_, X_, 3.2)] + [(i, j, 1.9) for i, j in brk if X_ not in (i, j)], "p", Xr)
r_ = Ro.align_vectors(Xr - Xr.mean(0), Xp - Xp.mean(0))[0]; rms = float(np.sqrt((((Xr - Xr.mean(0)) - r_.apply(Xp - Xp.mean(0))) ** 2).sum(1).mean()))
okrp = [tsrun.bonds_ok(rm, Xr), tsrun.bonds_ok(pm, Xp)]
res = dict(name=name, angle0=ang, seed=seed, placed=[fr_, fp_], ends_ok=okrp, rmsd_ends=round(rms, 2), ok=False)
def quit_(): json.dump(res, open(wd + "/res.json", "w"), indent=1); print("RES", json.dumps(res), flush=True); sys.exit()
if not all(okrp): res["error"] = "endpoint not intact"; quit_()
for kp, kl, al in ((0.003, -0.015, 1.2), (0.003, -0.015, 0.7), (0.006, -0.03, 0.7), (0.01, -0.05, 0.5)):
    open(wd + "/path.inp", "w").write(f"$path\n nrun=1\n npoint=25\n anopt=10\n kpush={kp}\n kpull={kl}\n ppull=0.05\n alp={al}\n$end\n")
    o = B.xtb("r.xyz --path p.xyz --input path.inp --namespace y", wd); open(wd + "/path.out", "w").write(o)
    if "No product" not in o: res["path_set"] = [kp, kl, al]; break
import glob
f = [x for x in glob.glob(wd + "/*xtbpath_ts.xyz")]
if not f: res["error"] = "no path"; quit_()
X1 = B.read_xyz(f[0])[1]; m_ = re.findall(r"forward\s+barrier \(kcal\)\s*:\s*(-?\d+\.\d+)", o); res["path_barrier_kJ"] = round(float(m_[-1]) * 4.184) if m_ else None
import geometric.engine, geometric.optimize, geometric.molecule
class Eng(geometric.engine.Engine):
    def calc_new(self, c, d):
        X = np.asarray(c).reshape(-1, 3); B.write_xyz_hp(wd + "/e.xyz", X * b2a)
        for f in ("e.e.engrad",):
            if os.path.exists(f"{wd}/{f}"): os.remove(f"{wd}/{f}")
        B.xtb("e.xyz --grad --namespace e", wd); T = [l for l in open(f"{wd}/e.e.engrad") if not l.startswith("#")]
        v = [float(t) for t in T if len(t.split()) == 1]; return {"energy": v[1], "gradient": np.array(v[2:2 + 3 * n])}
def hp(p, X): open(p, "w").write(f"{n}\n\n" + "".join(f"{s} {x:.10f} {y:.10f} {z:.10f}\n" for s, (x, y, z) in zip(sy, X)))
B.write_xyz_hp = hp
M = geometric.molecule.Molecule(); M.elem = sy; M.xyzs = [np.asarray(X1)]
try:
    P = geometric.optimize.run_optimizer(customengine=Eng(M), transition=True, hessian="first", input=wd + "/ts", maxiter=150, tmax=0.1, trust=0.05, convergence_set="GAU")
    Xt = np.asarray(P.xyzs[-1]); hp(wd + "/ts.xyz", Xt)
    o = B.xtb("ts.xyz --hess --namespace h", wd)
    fr = [float(x) for l in o.split("\n") if l.startswith("eigval :") for x in l.split(":")[1].split()]
    im = [f for f in fr if f < -40]; E = lambda t: float(re.findall(r"TOTAL ENERGY\s+(-?\d+\.\d+)", t)[-1])
    g = open(wd + "/h.g98.out").read().split("\n"); a = [i for i, l in enumerate(g) if l.strip().startswith("Atom AN")][0]
    V = np.array([[float(x) for x in l.split()[2:5]] for l in g[a + 1:a + 1 + n]]); V /= np.abs(V).max(); ends = []
    for sg, t in ((1, "a"), (-1, "b")):
        hp(f"{wd}/{t}.xyz", Xt + 0.25 * sg * V); oo = B.xtb(f"{t}.xyz --opt --namespace {t}", wd)
        _, Xe, _ = B.read_xyz(f"{wd}/{t}.xtbopt.xyz"); d = lambda i, j: np.linalg.norm(Xe[i] - Xe[j])
        k = "R" if tsrun.bonds_ok(rm, Xe) and d(N, X_) > 2.4 else "P" if tsrun.bonds_ok(pm, Xe) and d(X_, L_) > 2.4 else "other"
        ends.append((k, round(d(N, X_), 2), round(d(X_, L_), 2), round(E(oo), 5)))
    dd = lambda i, j: round(float(np.linalg.norm(Xt[i] - Xt[j])), 2)
    spect = all(np.linalg.norm(Xt[i] - Xt[j]) < 1.3 * (rc(sy[i]) + rc(sy[j])) for i, j in rb - bk)
    eR = [e[3] for e in ends if e[0] == "R"]
    res.update(imag=[round(f) for f in im], ends=ends, spectators=bool(spect), angle=round(float(angle(Xt, N, X_, L_))), NuX=dd(N, X_), XL=dd(X_, L_),
               relay=[(dd(*p) , dd(*q)) for p, q in zip([b for b in brk if X_ not in b], form[1:])],
               xtb_barrier_kJ=round((E(o) - eR[0]) * 2625.5) if eR else None,
               ok=bool(len(im) == 1 and spect and sorted(e[0] for e in ends) == ["P", "R"]))
except Exception as ex: res["error"] = repr(ex)[:150]
json.dump(res, open(wd + "/res.json", "w"), indent=1); print("RES", json.dumps(res), flush=True)
