"""Task 4: base exchange at a dative link, L' + A-L -> A-L' + L, in a cryo-solvent.
1. Back-side complex: L' donor on the A-L axis, 3.4 A from A, spun to stagger the methyls, lone pair pointing at A (GFN2 geometries from dative/).
2. GFN2 relaxed scan of A...D' down to bond length (A-L free) -> does A-L stretch as A-L' forms (associative,
   5-coordinate A) or does the energy climb until L has left (dissociative)?
3. B3LYP-D3BJ/def2-SVP + PCM single points on every scan frame; profile vs separated L' + A-L.
4. If the profile has an interior maximum: B3LYP-D3BJ/def2-SVP/PCM TS search with acn/ts_opt.ts_dft (finite-difference
   Hessians, every gradient saved -> restartable), then TZVP single point and GFN2 RRHO at T.
   If the energy rises monotonically to the dissociation limit, exchange is dissociative and its barrier is ~dG_diss.
Output cold/exchange/<name>.json. Usage: python exchange.py [name ...]"""
import os, sys, json, math, re
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "acn")); sys.path.insert(0, HERE)
import barrier as B, ts_opt as TS, val_mp2 as V
OUT = os.path.join(HERE, "exchange"); os.makedirs(OUT, exist_ok=True)
H2KJ, R = 2625.4996, 8.314462618e-3
# name: (adduct, incoming base, acid atom, end distance A-D' (A), solvent eps, T)
PAIRS = {"NMe3_x_NMe3-BMe3": ("NMe3-BMe3", "NMe3", "B", 1.68, 1.433, 77.0),
         "NMe3_x_NMe3-AlMe3": ("NMe3-AlMe3", "NMe3", "Al", 2.08, 1.77, 184.0),
         "PMe3_x_NMe3-BMe3": ("NMe3-BMe3", "PMe3", "B", 1.98, 1.433, 77.0)}


def rot(a, b):
    a, b = a / np.linalg.norm(a), b / np.linalg.norm(b); v = np.cross(a, b); c = float(a @ b)
    if np.linalg.norm(v) < 1e-8:
        return np.eye(3) if c > 0 else -np.eye(3)
    K = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
    return np.eye(3) + K + K @ K / (1 + c)


def build(add, nuc, el):
    A = V.rx(add); L = V.rx(nuc)
    sa = [s for s, _ in A]; XA = np.array([x for _, x in A]); sl = [s for s, _ in L]; XL = np.array([x for _, x in L])
    ia = sa.index(el); idn = min((i for i, s in enumerate(sa) if s in "NP"), key=lambda i: np.linalg.norm(XA[i] - XA[ia]))
    u = (XA[ia] - XA[idn]) / np.linalg.norm(XA[ia] - XA[idn])
    d = next(i for i, s in enumerate(sl) if s in ("N", "P"))
    nb = [j for j in range(len(sl)) if j != d and np.linalg.norm(XL[j] - XL[d]) < 1.9]
    lp = -sum((XL[j] - XL[d]) / np.linalg.norm(XL[j] - XL[d]) for j in nb)
    Rm = rot(lp, -u); best = None
    for t in np.linspace(0, 2 * np.pi, 24, endpoint=False):   # spin L' about the axis: stagger its methyls against A's
        K = np.array([[0, -u[2], u[1]], [u[2], 0, -u[0]], [-u[1], u[0], 0]]); Rt = np.eye(3) + np.sin(t) * K + (1 - np.cos(t)) * K @ K
        Xt = (XL - XL[d]) @ Rm.T @ Rt.T + XA[ia] + 3.4 * u
        m = min(np.linalg.norm(XA[:, None] - Xt[None], axis=2).min(), 9)
        if best is None or m > best[0]:
            best = (m, Xt)
    XLr = best[1]
    return sa + sl, np.vstack([XA, XLr]), ia, len(sa) + d, idn


def sp_svp(syms, X, eps):
    from pyscf import gto, dft, lib
    lib.num_threads(1)
    mol = gto.M(atom=[(s, tuple(x)) for s, x in zip(syms, X)], basis="def2-svp", verbose=0, max_memory=3000)
    mf = dft.RKS(mol).density_fit(); mf.xc = "b3lyp"; mf.disp = "d3bj"; mf.conv_tol = 1e-8; mf.max_cycle = 200
    mf = mf.PCM(); mf.with_solvent.method = "IEF-PCM"; mf.with_solvent.eps = eps
    return mf.kernel()


def sp_tz(syms, X):
    from pyscf import gto, dft, lib
    lib.num_threads(1)
    mol = gto.M(atom=[(s, tuple(x)) for s, x in zip(syms, X)], basis="def2-tzvp", verbose=0, max_memory=3000)
    mf = dft.RKS(mol).density_fit(); mf.xc = "b3lyp"; mf.disp = "d3bj"; mf.conv_tol = 1e-9
    return mf.kernel()


def g_rrho(wd, syms, X, T, tag):
    B.write_xyz(os.path.join(wd, tag + ".xyz"), syms, X)
    open(os.path.join(wd, tag + ".inp"), "w").write(f"$thermo\n temp={T}\n$end\n")
    o = B.xtb(f"{tag}.xyz --hess --input {tag}.inp --namespace {tag}", wd); G = None
    for line in o.splitlines():
        p = line.split()
        if len(p) >= 5 and p[0] == f"{T:.2f}":
            try:
                G = float(p[4])
            except ValueError:
                pass
    return G, len(re.findall(r"significant imaginary", o))


def run(name):
    out = os.path.join(OUT, name + ".json")
    if os.path.exists(out):
        return json.load(open(out))
    add, nuc, el, dend, eps, T = PAIRS[name]
    wd = os.path.join(OUT, "w_" + name); os.makedirs(wd, exist_ok=True); B.CHARGE = 0; B.EPS_NH3 = eps
    prof = os.path.join(wd, "profile.json")
    if not os.path.exists(prof):
        syms, X, ia, idp, idn = build(add, nuc, el)
        B.write_xyz(os.path.join(wd, "c0.xyz"), syms, X)
        open(os.path.join(wd, "scan.inp"), "w").write(
            f"$constrain\n force constant=1.0\n distance: {ia+1}, {idp+1}, 3.4\n$scan\n 1: 3.4, {dend}, 18\n$end\n$opt\n engine=lbfgs\n$end\n")
        B.xtb("c0.xyz --opt --input scan.inp", wd)
        fr = []
        L = open(os.path.join(wd, "xtbscan.log")).read().strip().splitlines(); n = int(L[0])
        for i in range(0, len(L), n + 2):
            blk = L[i + 2:i + 2 + n]
            fr.append(np.array([[float(v) for v in b.split()[1:4]] for b in blk]))
        ref = (sp_svp([s for s, _ in V.rx(add)], np.array([x for _, x in V.rx(add)]), eps)
               + sp_svp([s for s, _ in V.rx(nuc)], np.array([x for _, x in V.rx(nuc)]), eps))
        rows = []
        for k, Xk in enumerate(fr):
            rows.append(dict(k=k, d_new=float(np.linalg.norm(Xk[ia] - Xk[idp])), d_old=float(np.linalg.norm(Xk[ia] - Xk[idn])),
                             dE_svp=(sp_svp(syms, Xk, eps) - ref) * H2KJ))
            np.save(os.path.join(wd, f"f{k}.npy"), Xk)
            json.dump(dict(syms=syms, ia=ia, idp=idp, idn=idn, rows=rows), open(prof + ".part", "w"), indent=1)
            print(name, rows[-1], flush=True)
        os.replace(prof + ".part", prof)
    P = json.load(open(prof)); rows = P["rows"]; syms = P["syms"]
    E = [r["dE_svp"] for r in rows]; k = int(np.argmax(E))
    res = dict(name=name, T=T, eps=eps, profile=rows, k_max=k)
    if 0 < k < len(rows) - 1:
        Xg = np.load(os.path.join(wd, f"f{k}.npy"))
        tsx = os.path.join(wd, "ts_dft.xyz")
        if os.path.exists(tsx):
            _, Xt, _ = B.read_xyz(tsx); log = open(os.path.join(wd, "dft_nimag.txt")).read()
        else:
            _, Xt, log = TS.ts_dft(syms, Xg, wd); B.write_xyz(tsx, syms, Xt)
        Xt = np.asarray(Xt)
        Gt, nim = g_rrho(wd, syms, Xt, T, "tsh")
        Ja = {n: (json.load(open(os.path.join(V.DV, n + ".json")))) for n in (add, nuc)}
        Gsep = sum((Ja[n]["E_tz"] + Ja[n]["G_rrho"][min(Ja[n]["G_rrho"], key=lambda c: abs({"N2_77": 77, "CH4_94": 94, "C2H6_94": 94, "CH4_111": 111.7, "C2H6_184": 184, "gas298": 298.15}[c] - T))]) for n in (add, nuc)) * H2KJ
        Ets = sp_tz(syms, Xt)
        dE = (Ets - sum(Ja[n]["E_tz"] for n in (add, nuc))) * H2KJ
        dG = (Ets + Gt) * H2KJ - Gsep - R * T * math.log(0.0831446 * T)   # bimolecular: 1 M standard state
        dts = dict(d_new=float(np.linalg.norm(Xt[P["ia"]] - Xt[P["idp"]])), d_old=float(np.linalg.norm(Xt[P["ia"]] - Xt[P["idn"]])))
        res.update(mechanism="associative TS found", dft_hessian=log, xtb_imag_at_ts=nim, dE_tz_gas=dE, dG_act_1M=dG, ts_dist=dts)
    else:
        res.update(mechanism="no interior maximum on the back-side path: dissociative (barrier ~ dG_diss)")
    json.dump(res, open(out, "w"), indent=1)
    return res


if __name__ == "__main__":
    bad = False
    for n in (sys.argv[1:] or list(PAIRS)):
        try:
            r = run(n); print(n, r.get("mechanism"), r.get("dG_act_1M"), flush=True)
        except Exception as e:
            import traceback; traceback.print_exc(); print("FAIL", n, repr(e), flush=True); bad = True
    sys.exit(1 if bad else 0)
