"""Coordinator follow-ups to the HF barriers (one DFT process, checkpointed, resumable).
1. HF_PAO_shuttle: pre-reaction complex. The TS is pushed along its imaginary mode toward the reactant side and
   minimised at B3LYP-D3BJ/def2-SVP+PCM(HF), then gets the same composite (TZVP + PCM(SVP) + xTB RRHO) as the TS.
   Intrinsic barrier = G(TS) - G(complex), both one species at 1 M. The HF molecules are pure liquid in the
   separated reference (G_solvent), which is the neat-HF standard state.
2. HF_PA1_shuttle: the TS optimisation collapsed to a minimum. New guess from a DFT (SVP+PCM) relaxed scan along the
   xTB path (all forming/breaking distances interpolated, points k=3..13 of 20). The highest point seeds a new
   TS run, HF_PA1_v2, through ts_opt.run (FD Hessian, geomeTRIC TS, FD check, composite).
Output: ts/HF_PAO_precx.json, ts/HF_PA1_v2.json.
"""
import json, os, sys, math, shutil
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import barrier as B
import ts_opt as T
B.REACTIONS["HF_PA1_v2"] = B.REACTIONS["HF_PA1_shuttle"]
from pyscf.geomopt.geometric_solver import kernel


def opt_min(syms, X, wd, cons=None, tag="min"):
    """Minimise (optionally with distance constraints); resumes from the last frame of <tag>_optim.xyz."""
    log = os.path.join(wd, tag); traj = log + "_optim.xyz"; done = os.path.join(wd, tag + "_done.xyz")
    if os.path.exists(done):
        s, Xd, _ = B.read_xyz(done); return s, np.array(Xd)
    k = 0
    while os.path.exists(f"{traj}.part{k}"):
        k += 1
    if os.path.exists(traj):
        os.rename(traj, f"{traj}.part{k}")
    parts = [f"{traj}.part{i}" for i in range(k + 1) if os.path.exists(f"{traj}.part{i}")]
    if parts:
        L = open(parts[-1]).read().strip().splitlines(); n = int(L[0]); fr = L[-n:]
        syms = [l.split()[0] for l in fr]; X = np.array([[float(v) for v in l.split()[1:4]] for l in fr])
    kw = {}
    if cons:
        cf = os.path.join(wd, tag + ".cons")
        open(cf, "w").write("$set\n" + "".join(f"distance {i+1} {j+1} {d:.4f}\n" for i, j, d in cons))
        kw["constraints"] = cf
    ok, mol = kernel(T._mf(syms, X, wd), maxsteps=150, prefix=log, **kw)
    if not ok:
        print("NOT converged:", log, flush=True)
        if not cons:                       # a scan point is only a guess; a minimum must converge (a retry resumes)
            raise RuntimeError("minimisation not converged: " + log)
    Xo = mol.atom_coords(unit="Angstrom"); so = [mol.atom_symbol(i) for i in range(mol.natm)]
    B.write_xyz(done, so, Xo)
    return so, Xo


def G_sep(name):
    import analyze
    nu, el, _, sh = B.REACTIONS[name]; g = 0.0
    for s in [nu, el]:
        x = analyze.G_solvent(B.SOLV) if s == B.SOLVENTS[B.SOLV][0] else analyze.G_solute(s, B.SOLV)
        if x is None:
            d = analyze.load(s); gk = min(d["G_rrho"], key=lambda k: abs(float(k) - B.T))
            x = (d["E_gas"] + d["E_d3"] + d["dG_pcm_svp"][B.SOLV] + d["G_rrho"][gk]) * B.H2KJ + B.R * B.T * math.log(0.0831446 * B.T)
        g += x
    if sh == 1:
        g += analyze.G_solvent(B.SOLV)
    return g


def G_comp(syms, X, wd, tag):
    p = os.path.join(wd, tag + "_G.json")
    if os.path.exists(p):
        return json.load(open(p))["G"]
    B.write_xyz(os.path.join(wd, tag + ".xyz"), syms, X)
    d = B.dft_points(syms, X, B.EPS_NH3); Gr, _ = B.g_rrho(wd, tag + ".xyz", tag + "h")
    G = (d["E_tz"] + d["E_d3"] + d["dG_pcm"] + Gr) * B.H2KJ + B.R * B.T * math.log(0.0831446 * B.T)
    json.dump(dict(G=G, **d, G_rrho=Gr), open(p, "w"), indent=1)
    return G


def pao_precx(name="HF_PAO_shuttle"):
    out = os.path.join(T.OUT, name.replace("_shuttle", "") + "_precx.json")
    if os.path.exists(out):
        return
    wd = os.path.join(B.HERE, "work_tsopt", name)
    st, Xt, _ = B.read_xyz(os.path.join(wd, "ts_conv.xyz")); Xt = np.array(Xt)
    H = T.fd_hessian(st, Xt, wd, "conv")                     # cached displacements: no new gradients
    from pyscf.data import elements
    m = np.repeat([elements.MASSES[elements.charge(s)] for s in st], 3)
    w, V = np.linalg.eigh(H / np.sqrt(np.outer(m, m)))
    q = (V[:, 0] / np.sqrt(m)).reshape(-1, 3); q /= np.abs(q).max()
    _, Xr, _ = B.read_xyz(os.path.join(wd, "r.xtbopt.xyz")); Xr = np.array(Xr)
    wd2 = os.path.join(wd, "precx_conv"); os.makedirs(wd2, exist_ok=True)
    if not os.path.exists(os.path.join(wd2, "start.xyz")):
        c = [Xt + s * 0.25 * q for s in (1, -1)]                # 0.25 A max-atom step; reactant side = closer to r
        X0 = min(c, key=lambda Y: np.linalg.norm(Y - Xr))
        B.write_xyz(os.path.join(wd2, "start.xyz"), st, X0)
    s0, X0, _ = B.read_xyz(os.path.join(wd2, "start.xyz"))
    sc, Xc = opt_min(s0, np.array(X0), wd2, tag="cx")
    Gc = G_comp(sc, Xc, wd2, "cx")
    ts = json.load(open(os.path.join(T.OUT, name + ".json")))
    Gs = G_sep(name); Gt = ts["dG_act"] + Gs
    res = dict(name=name, dG_act_vs_separated=ts["dG_act"], dG_bind_complex=Gc - Gs, dG_act_intrinsic=Gt - Gc,
               T=B.T, note="intrinsic = G(TS) - G(pre-complex), same atoms, 1 M; HF reference is neat liquid")
    json.dump(res, open(out, "w"), indent=1)
    print(name, res, flush=True)


def pa1_scan():
    name = "HF_PA1_shuttle"; wd = os.path.join(B.HERE, "work_tsopt", name)
    nu, el, kind, sh = B.REACTIONS[name]
    _, _, _, form, brk = B.build(nu, el, kind, sh)
    pairs = [(i, j) for i, j, _ in form] + list(brk)
    _, Xr, _ = B.read_xyz(os.path.join(wd, "r.xtbopt.xyz")); _, Xp, _ = B.read_xyz(os.path.join(wd, "p.xtbopt.xyz"))
    d_r = [float(np.linalg.norm(np.array(Xr[i]) - np.array(Xr[j]))) for i, j in pairs]
    d_p = [float(np.linalg.norm(np.array(Xp[i]) - np.array(Xp[j]))) for i, j in pairs]
    wd2 = os.path.join(wd, "dftscan"); os.makedirs(wd2, exist_ok=True)
    E = {}
    for k in range(3, 14, 2):
        f = os.path.join(wd2, f"k{k}.json")
        if not os.path.exists(f):
            sk, Xk, _ = B.read_xyz(os.path.join(wd, f"s{k}.xtbopt.xyz"))
            cons = [(i, j, dr + k / 20 * (dp - dr)) for (i, j), dr, dp in zip(pairs, d_r, d_p)]
            so, Xo = opt_min(sk, np.array(Xk), wd2, cons=cons, tag=f"k{k}")
            mf = T._mf(so, Xo, wd2); e = float(mf.kernel())
            json.dump(dict(k=k, E=e), open(f, "w"))
        E[k] = json.load(open(f))["E"]
        print("scan", k, E[k], flush=True)
    kmax = max(E, key=E.get)
    return kmax, wd2


def pa1_v2():
    if os.path.exists(os.path.join(T.OUT, "HF_PA1_v2.json")):
        return
    kmax, wd2 = pa1_scan()
    B.REACTIONS["HF_PA1_v2"] = B.REACTIONS["HF_PA1_shuttle"]
    wd = os.path.join(B.HERE, "work_tsopt", "HF_PA1_v2"); os.makedirs(wd, exist_ok=True)
    so, Xo, _ = B.read_xyz(os.path.join(wd2, f"k{kmax}_done.xyz"))
    B.write_xyz(os.path.join(wd, "s0.xtbopt.xyz"), so, Xo)
    T.soft_scan = lambda n, w: (None, None, 0, [0.0], (B.REACTIONS[n][0], B.REACTIONS[n][1], B.REACTIONS[n][3]))
    print(T.run("HF_PA1_v2"), "| DFT scan max k =", kmax, flush=True)


if __name__ == "__main__":
    if os.path.exists(os.path.join(B.HERE, "PAUSED")):     # coordinator, 22 Dec: HF barrier reruns stopped
        print("PAUSED: delete ts2/PAUSED to resume", flush=True); sys.exit(0)
    n = sys.argv[1]                        # PA1 | HF_PAO_shuttle | HF_BN_shuttle ; an error gives exit code 1
    if n == "PA1":
        n = "HF_PA1_v2"; w = os.path.join(B.HERE, "work_tsopt"); pa1_v2()
        shutil.copy(f"{w}/HF_PA1_shuttle/r.xtbopt.xyz", f"{w}/{n}/r.xtbopt.xyz"); pao_precx(n)
    else:
        print(T.run(n), flush=True)
        pao_precx(n)
