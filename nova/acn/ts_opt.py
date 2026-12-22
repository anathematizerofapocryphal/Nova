"""Proper DFT transition states for the key additions (NH3-shuttle mechanism, liquid NH3 at 240 K).

1. Reactant and product complexes on one atom ordering (barrier.build), xTB.
2. Soft relaxed xTB scan of the changing bonds (20 steps) -> highest point = TS guess.
3. geomeTRIC TS optimisation at B3LYP-D3BJ/def2-SVP with IEF-PCM(NH3), numerical Hessian first and last
   (confirms exactly one imaginary mode).
4. B3LYP-D3BJ/def2-TZVP gas + PCM(SVP) single point, xTB RRHO (240 K) at the TS; separated reactants from the
   solvolysis cache (same composite level), 1 M standard state, NH3 as pure liquid.
Usage: python ts_opt.py <reaction name> [...]   -> ts/<name>.json
"""
import json, os, sys, time, math, re
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import barrier as B
from rdkit import Chem

OUT = os.path.join(B.HERE, "ts"); os.makedirs(OUT, exist_ok=True)


RCOV = {"H": .31, "B": .84, "C": .76, "N": .71, "O": .66, "F": .57, "Si": 1.11, "P": 1.07, "S": 1.05, "Cl": 1.02}


def bond_sets(rmol, pmol, form, brk):
    """keep = bonds present in both reactant and product (must survive); allowed = every bond either side may have."""
    f = lambda m: {tuple(sorted((x.GetBeginAtomIdx(), x.GetEndAtomIdx()))) for x in m.GetBonds()}
    r, p = f(rmol), f(pmol)
    return r & p, r | p | {tuple(sorted(x[:2])) for x in form} | {tuple(sorted(x)) for x in brk}


def bond_errors(syms, X, keep, allowed):
    """(heavy-atom errors, H errors): kept bonds that broke and contacts that belong to neither reactant nor product."""
    D = np.linalg.norm(X[:, None] - X[None], axis=2); heavy, hyd = [], []
    for i in range(len(syms)):
        for j in range(i + 1, len(syms)):
            r = D[i, j] / (RCOV[syms[i]] + RCOV[syms[j]]); e = None
            if (i, j) in keep and r > 1.3: e = "lost"
            elif (i, j) not in allowed and r < 1.2 and not (syms[i] == syms[j] == "H"): e = "extra"
            if e:
                (hyd if "H" in (syms[i], syms[j]) else heavy).append(f"{e} {syms[i]}{i}-{syms[j]}{j} {D[i, j]:.2f}")
    return heavy, hyd


def place(syms, X, frags, pre, seed, nstart=12):
    """Rigid-body placement of the fragments: reacting pairs near their target distances, no clashes anywhere else."""
    from scipy.optimize import minimize
    from scipy.spatial.transform import Rotation as Ro
    rng = np.random.default_rng(seed); n = len(syms); fr = np.zeros(n, int)
    for k, f in enumerate(frags): fr[list(f)] = k
    hv = np.array([x != "H" for x in syms]); hh = hv[:, None].astype(int) + hv[None]
    dmin = np.choose(hh, [2.0, 2.4, 3.1]); inter = np.triu(fr[:, None] != fr[None])
    for i, j, _ in pre: inter[min(i, j), max(i, j)] = False
    X0 = X.copy(); mv = [k for k in range(len(frags)) if k != 1]            # fragment 1 (electrophile) stays put
    for k in range(len(frags)): X0[fr == k] -= X0[fr == k].mean(0)
    def geo(q):
        Y = X0.copy()
        for m, k in enumerate(mv): Y[fr == k] = Ro.from_rotvec(q[6*m+3:6*m+6]).apply(X0[fr == k]) + q[6*m:6*m+3]
        return Y
    def cost(q):
        Y = geo(q); D = np.linalg.norm(Y[:, None] - Y[None], axis=2)
        return sum((D[i, j] - t) ** 2 for i, j, t in pre) + 3 * (np.clip(dmin - D, 0, None)[inter] ** 2).sum()
    best = None
    for _ in range(nstart):
        q = np.concatenate([np.r_[(lambda u: 5 * u / np.linalg.norm(u))(rng.normal(size=3)), rng.normal(size=3) * 1.5] for _ in mv])
        o = minimize(cost, q, method="L-BFGS-B", options=dict(maxiter=150))
        if best is None or o.fun < best.fun: best = o
    return geo(best.x), float(best.fun)


syms0 = lambda m, i: m.GetAtomWithIdx(i).GetSymbol()


def soft_scan(name, wd, tries=6):
    """xTB restrained scan from reactant complex to product. Every bond that should not change is restrained too, and
    a start whose geometry stops being the intended molecules (H included) is rejected (22 Dec fix)."""
    nu, el, kind, sh = B.REACTIONS[name]
    rmol, pmol, (a, b), form, brk = B.build(nu, el, kind, sh)
    if kind.startswith("subst:") and rmol.GetAtomWithIdx(b).GetSymbol() == "C" and rmol.GetAtomWithIdx(b).GetDegree() == 4:
        raise ValueError(f"{name}: 'subst:' moves the proton in the same step, which keeps the attacker off the back of a saturated carbon; use 'sn2:'")
    keep, allowed = bond_sets(rmol, pmol, form, brk)
    nuH = []
    if sh in (2, 3, 4) and not kind.startswith("sn2:") and brk:   # cationic acid: it only DONATES its proton (it cannot take one first); the attacking N keeps its H
        # 22 Dec (C0): "and brk" guards kinds that break nothing, such as "add:", where there is no N-H to strip.
        nuH = [brk[0]]; form = [form[0]] + form[2:]; brk = brk[1:]
    frags = Chem.GetMolFrags(rmol); one = len(frags) == 1
    pre = [] if one else [(a, b, 2.9)] + [(i, j, 1.95) for i, j, _ in form[1:]]
    # SN2 must come from behind: hold Nu...L near the sum of the two bonds along the scan (otherwise xTB drifts to a frontside path)
    line = [(a, brk[0][1], 4.33, 4.10) if syms0(rmol, b) == "C" else (a, brk[0][1], 4.55, 4.35)] if kind.startswith("sn2:") else []; pre = pre + [(i, j, d0) for i, j, d0, _ in line]
    if line and sh == 2:   # counterion: a spectator, started with one N-H on the anion's O(-); nothing holds it there later
        o = [x.GetIdx() for x in rmol.GetAtoms() if x.GetFormalCharge() < 0][0]; q = [x for x in rmol.GetAtoms() if x.GetFormalCharge() > 0][-1]
        pair = [(next(x.GetIdx() for x in q.GetNeighbors() if x.GetSymbol() == "H"), o, 1.75)]
    elif kind.startswith("add:") and sh == 2:
        # 22 Dec (C0): the acid must be held on the P=O for the first step of an acid route. The branch above
        # finds it by formal charge, but in THESE reactants nothing is charged yet: the oxide only appears in the
        # product. So locate the O by its double bond to the attacked atom instead.
        o = next(x.GetIdx() for x in rmol.GetAtomWithIdx(b).GetNeighbors() if x.GetSymbol() == "O"
                 and rmol.GetBondBetweenAtoms(b, x.GetIdx()).GetBondType() == Chem.BondType.DOUBLE)
        q = [x for x in rmol.GetAtoms() if x.GetFormalCharge() > 0][-1]
        pair = [(next(x.GetIdx() for x in q.GetNeighbors() if x.GetSymbol() == "H"), o, 1.75)]
    else: pair = []
    syms, X = B.embed(rmol, 3)
    for k, f in enumerate(frags): X[list(f)] += np.array([20.0 * k, 0, 0]) - X[list(f)].mean(0)
    B.write_xyz(os.path.join(wd, "f0.xyz"), syms, X)                        # fragments far apart: their own geometries
    open(os.path.join(wd, "lb.inp"), "w").write("$opt\n engine=lbfgs\n$end\n")
    B.xtb("f0.xyz --opt --input lb.inp --namespace f", wd)
    _, Xf, _ = B.read_xyz(os.path.join(wd, "f.xtbopt.xyz"))
    far = ""
    if name in B.APART:
        q = Chem.MolFromSmarts(B.APART[name]); mp = {z.GetAtomMapNum(): z.GetIdx() for z in q.GetAtoms() if z.GetAtomMapNum()}
        i, j = (rmol.GetSubstructMatches(q)[0][mp[k]] for k in (1, 2)); far = f" distance: {i+1}, {j+1}, 3.6\n"
        open(os.path.join(wd, "f.inp"), "w").write("$constrain\n force constant=0.5\n" + far + "$end\n$opt\n engine=lbfgs\n$end\n")
        B.xtb("f0.xyz --opt --input f.inp --namespace f", wd); _, Xf, _ = B.read_xyz(os.path.join(wd, "f.xtbopt.xyz"))
    hold = far + "".join(f" distance: {i+1}, {j+1}, {np.linalg.norm(Xf[i] - Xf[j]):.4f}\n" for i, j in sorted(keep) + nuH)
    def con(fn, pairs, fc):
        open(os.path.join(wd, fn), "w").write(f"$constrain\n force constant={fc}\n" + hold + "".join(
            f" distance: {i+1}, {j+1}, {d:.4f}\n" for i, j, d in pairs) + "$end\n$opt\n engine=lbfgs\n$end\n")
    def opt(src, inp, ns):                       # never read a leftover geometry from an earlier try
        out = os.path.join(wd, ns + ".xtbopt.xyz")
        if os.path.exists(out): os.remove(out)
        B.xtb(f"{src} --opt --input {inp} --namespace {ns}", wd)
    def bad(f):
        if not os.path.exists(os.path.join(wd, f)): return ["xtb optimisation failed"]
        sy, Y, _ = B.read_xyz(os.path.join(wd, f)); h, y = bond_errors(sy, Y, keep, allowed); return h + y
    why = []
    for t in range(tries):
        X0 = B.embed(rmol, 3 + t)[1] if one else place(syms, Xf, frags, pre + pair, 3 + t)[0]; B.write_xyz(os.path.join(wd, "r0.xyz"), syms, X0)
        own = [(i, j, float(np.linalg.norm(Xf[i] - Xf[j]))) for i, j in brk]  # bonds that break later are still whole here
        con("c.inp", pre + own, 0.5)
        opt("r0.xyz", "c.inp", "r")
        e = bad("r.xtbopt.xyz")
        if e: why.append(f"try {t}: reactant complex {e[:3]}"); print(why[-1], flush=True); continue
        _, Xr, _ = B.read_xyz(os.path.join(wd, "r.xtbopt.xyz"))
        con("pc.inp", [(i, j, d) for i, j, d in form] + [(i, j, 2.6) for i, j in brk] + [(i, j, d1) for i, j, _, d1 in line], 1.0)
        opt("r.xtbopt.xyz", "pc.inp", "p")
        e = bad("p.xtbopt.xyz")
        if e: why.append(f"try {t}: product {e[:3]}"); print(why[-1], flush=True); continue
        _, Xp, _ = B.read_xyz(os.path.join(wd, "p.xtbopt.xyz"))
        pairs = [(i, j) for i, j, _ in form] + list(brk) + [x[:2] for x in line]; dist = lambda Y: [float(np.linalg.norm(Y[i] - Y[j])) for i, j in pairs]
        d_r, d_p, prev, scan, N, errs = dist(Xr), dist(Xp), "r.xtbopt.xyz", [], 20, []
        for k in range(N + 1):
            f = k / N
            con(f"s{k}.inp", [(i, j, dr + f * (dp - dr)) for (i, j), dr, dp in zip(pairs, d_r, d_p)], 0.5)
            opt(prev, f"s{k}.inp", f"s{k}")
            prev = f"s{k}.xtbopt.xyz"; errs.append(bad(prev))
            if one: errs[-1] = [e for e in errs[-1] if not (e.startswith("extra") and f"H{a}" in re.split("[ -]", e))]   # the moving H may brush past a neighbour
            if not os.path.exists(os.path.join(wd, prev)): break
            # energy without the restraint penalty: single point
            o = B.xtb(f"{prev} --sp --namespace e{k}", wd)
            scan.append(float(re.findall(r"TOTAL ENERGY\s+(-?\d+\.\d+)", o)[-1]))
        if len(scan) <= N: why.append(f"try {t}: xtb failed at scan step {len(scan)}"); print(why[-1], flush=True); continue
        k = int(np.argmax(scan)); bads = [i for i in range(k + 1) if errs[i]]
        if bads: why.append(f"try {t}: scan step {bads[0]} {errs[bads[0]][:3]}"); print(why[-1], flush=True); continue
        if k in (0, N): why.append(f"try {t}: no maximum inside the scan (step {k})"); print(why[-1], flush=True); continue
        # Does the lowest mode of the guess lead to the reactants on one side? If not, the search would follow something else
        # (amm_PN1_NH4, 22 Dec: a proton hopping between two N while the link stood still). Tested on 5 good guesses and that bad one.
        sy, Xg, _ = B.read_xyz(os.path.join(wd, f"s{k}.xtbopt.xyz")); dh = downhill(name, sy, Xg, xtb_hess(sy, Xg, wd), wd)
        if kind.startswith("sn2:"):
            try: path_check(name, sy, Xg)      # attack angle: a frontside path also joins reactants to products, so the test above misses it
            except RuntimeError as e: why.append(f"try {t}: {e}"); print(why[-1], flush=True); continue
        if not dh["connects_reactant"]: why.append(f"try {t}: guess mode leads to {dh['dplus']} / {dh['dminus']}"); print(why[-1], flush=True); continue
        print(f"scan ok on try {t}: maximum at step {k}, {(scan[k] - scan[0]) * 627.5095:.1f} kcal/mol", flush=True)
        json.dump(dict(k=k, scan=scan), open(os.path.join(wd, "scan.json"), "w"))
        return syms, Xr, k, scan, (nu, el, sh)
    raise RuntimeError("no scan kept the intended molecules: " + " | ".join(why))


def path_check(name, syms, X):
    """After the DFT search: is this still the reaction that was asked for? Raises if the molecule changed or came apart."""
    nu, el, kind, sh = B.REACTIONS[name]
    rmol, pmol, (a, b), form, brk = B.build(nu, el, kind, sh)
    heavy, hyd = bond_errors(syms, X, *bond_sets(rmol, pmol, form, brk))
    d = float(np.linalg.norm(X[a] - X[b])); lim = 1.9 * (RCOV[syms[a]] + RCOV[syms[b]])
    if kind.startswith("sn2:"):
        i, j = brk[0]; u, v = X[a] - X[i], X[j] - X[i]; ang = float(np.degrees(np.arccos(u @ v / np.linalg.norm(u) / np.linalg.norm(v))))
        if ang < 155: raise RuntimeError(f"not a backside SN2: Nu-C-L angle {ang:.0f}")
    if heavy or d > lim:
        raise RuntimeError(f"wrong reaction: attacking atom {d:.2f} A from its target (limit {lim:.2f}); {heavy}")
    return dict(attack_dist=round(d, 2), h_path="as intended" if not hyd else hyd,
                form=[round(float(np.linalg.norm(X[i] - X[j])), 2) for i, j, _ in form],
                brk=[round(float(np.linalg.norm(X[i] - X[j])), 2) for i, j in brk])


def _mf(syms, Xb):
    from pyscf import gto, dft, lib
    lib.num_threads(1)
    mol = gto.M(atom=[(s, tuple(x)) for s, x in zip(syms, Xb)], unit="Bohr", basis="def2-svp", charge=B.CHARGE, verbose=0)
    mf = dft.RKS(mol).density_fit(); mf.xc = "b3lyp"; mf.disp = "d3bj"; mf.conv_tol = 1e-9; mf.max_cycle = 300; mf.diis_space = 12; mf.level_shift = 0.1
    mf = mf.PCM(); mf.with_solvent.method = "IEF-PCM"; mf.with_solvent.eps = B.EPS_NH3
    return mf


def fd_hess(syms, Xa, d, h=1.0e-3):
    """Central-difference Cartesian Hessian (Hartree/Bohr^2), geomeTRIC's step. Every gradient is saved as it
    finishes (about 2-5 min each), so a restart loses at most one gradient."""
    import numpy as np
    os.makedirs(d, exist_ok=True)
    x0 = (np.asarray(Xa) / 0.52917721092).ravel(); n = x0.size
    # Saved gradients are only valid at the geometry they were made for. A row whose + and - gradients come from
    # geometries 1e-3 bohr apart is wrong by ~100%, so a changed geometry means starting this Hessian again.
    fx = os.path.join(d, "x0.npy")
    if os.path.exists(fx):
        old = np.load(fx)
        if old.size == n and np.abs(old - x0).max() < 1e-5:
            x0 = old
        else:
            os.rename(d, f"{d}.stale{int(time.time())}"); os.makedirs(d)
            print(f"fd_hess {d}: geometry changed, old gradients set aside", flush=True)
    np.save(fx, x0)
    H = np.zeros((n, n)); dm0 = None
    have = lambda i, t: os.path.exists(os.path.join(d, f"{i:03d}{t}.npy"))
    for i in range(n):
        g = []
        # Start both displaced SCFs from the density at x0: 25-45% less time per gradient, Hessian elements equal to the
        # cold ones within 8e-5 (22 Dec, 2 rows of PA1). A half-finished row is completed cold, so + and - always match.
        warm = not have(i, "p") and not have(i, "m")
        if warm and dm0 is None:
            m0 = _mf(syms, x0.reshape(-1, 3)); m0.kernel(); dm0 = m0.make_rdm1()
        for sgn, t in ((1, "p"), (-1, "m")):
            f = os.path.join(d, f"{i:03d}{t}.npy")
            if not os.path.exists(f):
                x = x0.copy(); x[i] += sgn * h
                mf = _mf(syms, x.reshape(-1, 3))
                if warm: mf.conv_tol_grad = 1e-6
                mf.kernel(dm0 if warm else None)
                if not mf.converged: raise RuntimeError(f"SCF not converged in {d}, row {i}{t}")
                gr = mf.nuc_grad_method().kernel()
                np.save(f[:-4] + ".tmp.npy", gr); os.replace(f[:-4] + ".tmp.npy", f)
            g.append(np.load(f).ravel())
        H[i] = (g[0] - g[1]) / (2 * h)
        print(f"fd_hess {d}: row {i + 1}/{n}", flush=True)
    return 0.5 * (H + H.T)


def xtb_hess(syms, Xa, wd):
    """GFN2 Hessian as the START of a TS search. Tested 22 Dec on 4 DFT Hessians: overlap with the DFT TS mode 0.86-0.98
    in 3, second mode (0.93) in the 4th. Never used to judge a result."""
    B.write_xyz(os.path.join(wd, "xh.xyz"), syms, Xa); f = os.path.join(wd, "xh.hessian")
    if os.path.exists(f): os.remove(f)
    B.xtb("xh.xyz --hess --namespace xh", wd)
    v = [float(t) for l in open(f) if "$" not in l for t in l.split()]
    return np.array(v).reshape(3 * len(syms), -1)


def n_imag(syms, Xa, H):
    """Imaginary modes (< -50 cm-1) after projecting out translations and rotations (pyscf thermo)."""
    import numpy as np
    from pyscf import gto
    from pyscf.hessian import thermo
    mol = gto.M(atom=[(s, tuple(x)) for s, x in zip(syms, Xa)], basis="sto-3g", charge=B.CHARGE, spin=None, verbose=0)
    n = len(syms)
    f = np.asarray(thermo.harmonic_analysis(mol, H.reshape(n, 3, n, 3).transpose(0, 2, 1, 3))["freq_wavenumber"])
    cm = np.where(np.abs(f.imag) > 1e-6, -np.abs(f.imag), f.real) if np.iscomplexobj(f) else f
    return int((cm < -50).sum()), [round(float(v)) for v in sorted(cm)[:3]]


def ts_dft(syms, X, wd, rounds=4, maxsteps=80, name=None):
    """DFT TS search that checkpoints: saves the guess, every Hessian gradient and every optimisation step.
    A search that does not converge in maxsteps continues from where it stopped with a fresh Hessian (next round).
    The final Hessian is only ever done at a converged geometry (ts_conv.xyz), which is reused on restart."""
    import numpy as np
    from pyscf.geomopt.geometric_solver import kernel
    fin = os.path.join(wd, "ts_conv.xyz")
    for r in range(rounds):
        if os.path.exists(fin):
            break
        nxt = os.path.join(wd, f"ts_round{r + 1}.xyz")
        if os.path.exists(nxt):
            continue
        tag = f"_r{r}" if r else ""
        guess = os.path.join(wd, f"ts_round{r}.xyz" if r else "ts_guess.xyz")
        last = os.path.join(wd, f"ts_last{tag}.xyz")
        if not os.path.exists(guess):
            B.write_xyz(guess, syms, X)
        syms, X, _ = B.read_xyz(guess)   # same rounded coords on every restart
        hdir = os.path.join(wd, f"fdh_r{r}" if r else "fdh_guess")
        full = os.path.isdir(hdir) and len([f for f in os.listdir(hdir) if re.fullmatch(r"\d{3}[pm]\.npy", f)]) == 6 * len(syms)
        if r == 0 and not full:   # first round: GFN2 Hessian (seconds, not a day); later rounds and the final check use DFT
            H0 = xtb_hess(syms, X, wd)
        else:
            H0 = fd_hess(syms, X, hdir)
        print(f"round {r}: Hessian at the start has", n_imag(syms, X, H0), flush=True)
        start = X
        if os.path.exists(last):
            syms, start, _ = B.read_xyz(last); print("resuming TS search from", last, flush=True)
        log = os.path.join(wd, "geomeTRIC")
        mf = _mf(syms, np.asarray(start) / 0.52917721092)
        hd = log + ".tmp/hessian"; os.makedirs(hd, exist_ok=True)       # seed geomeTRIC's own Hessian cache
        for f in os.listdir(hd):
            if f.startswith(("hessian", "coords")):
                os.remove(os.path.join(hd, f))
        np.savetxt(os.path.join(hd, "hessian.txt"), H0)
        Xa = mf.mol.atom_coords(unit="Angstrom")
        open(os.path.join(hd, "coords.xyz"), "w").write(f"{len(syms)}\n\n" + "".join(
            f"{s} {x:.10f} {y:.10f} {z:.10f}\n" for s, (x, y, z) in zip(syms, Xa)))

        def save_step(env):
            m = env.get("mol")
            if m is not None:
                B.write_xyz(last + ".tmp", syms, m.atom_coords(unit="Angstrom")); os.replace(last + ".tmp", last)
        ok, mt = kernel(mf, transition=True, hessian="first", maxsteps=maxsteps, prefix=log, callback=save_step)
        out = fin if ok else nxt
        B.write_xyz(out + ".tmp", [mt.atom_symbol(i) for i in range(mt.natm)], mt.atom_coords(unit="Angstrom"))
        os.replace(out + ".tmp", out)
        print(f"round {r}: TS search", "CONVERGED" if ok else "NOT converged", flush=True)
        if name: print("path check:", path_check(name, *B.read_xyz(out)[:2]), flush=True)   # raises on a wrong reaction
    if not os.path.exists(fin):
        raise RuntimeError(f"TS search not converged after {rounds} rounds")
    syms_t, Xt, _ = B.read_xyz(fin)
    if name: path_check(name, syms_t, Xt)
    Hf = fd_hess(syms_t, Xt, os.path.join(wd, "fdh_final"))
    ni, low = n_imag(syms_t, Xt, Hf)   # replaces geomeTRIC's uncached "last"
    txt = f"DFT final Hessian: {ni} imaginary modes; lowest {low}"
    print(txt, flush=True); open(os.path.join(wd, "dft_nimag.txt"), "w").write(txt)
    if name:
        v = dict(n_imag=ni, **downhill(name, syms_t, Xt, Hf, wd)); v["valid"] = ni == 1 and v["connects_reactant"]
        json.dump(v, open(os.path.join(wd, "verdict.json"), "w"), indent=1); print("verdict:", v, flush=True)
    return syms_t, Xt, txt


def cat_G(smi):
    """Composite G (kJ/mol, 1 M, PCM NH3, 240 K) of a cationic relay catalyst, same level as the solvolysis cache."""
    from rdkit import Chem
    from rdkit.Chem import AllChem
    p = os.path.join(OUT, "cat_" + re.sub(r"[^A-Za-z0-9]", "_", smi) + ".json")
    if os.path.exists(p):
        return json.load(open(p))["G"]
    wd = os.path.join(B.HERE, "work_tsopt", "cat_" + re.sub(r"[^A-Za-z0-9]", "_", smi)); os.makedirs(wd, exist_ok=True)
    m = Chem.AddHs(Chem.MolFromSmiles(smi)); old = B.CHARGE; B.CHARGE = Chem.GetFormalCharge(m); best = None
    # lowest of 8 GFN2 conformers, as solvolysis/run.py does for the neutral species (one conformer was 6.2 kJ/mol too high for (MeO)2PO2-)
    for c in AllChem.EmbedMultipleConfs(m, numConfs=1 if m.GetNumAtoms() <= 5 else 8, randomSeed=7):
        B.write_xyz(os.path.join(wd, "c0.xyz"), [a.GetSymbol() for a in m.GetAtoms()], m.GetConformer(c).GetPositions())
        o = re.findall(r"TOTAL ENERGY\s+(-?\d+\.\d+)", B.xtb(f"c0.xyz --opt tight --namespace c{c}", wd))
        if o and (best is None or float(o[-1]) < best[0]): best = (float(o[-1]), c)
    os.replace(os.path.join(wd, f"c{best[1]}.xtbopt.xyz"), os.path.join(wd, "c.xtbopt.xyz"))
    sy, X, _ = B.read_xyz(os.path.join(wd, "c.xtbopt.xyz"))
    d = B.dft_points(sy, X, B.EPS_NH3); Gr, _ = B.g_rrho(wd, "c.xtbopt.xyz", "ch")
    B.CHARGE = old
    G = (d["E_tz"] + d["E_d3"] + d["dG_pcm"] + Gr) * B.H2KJ + B.R * B.T * math.log(0.0831446 * B.T)
    json.dump(dict(smi=smi, G=G, **d, G_rrho=Gr), open(p, "w"), indent=1)
    return G


def total_charge(name):
    """Nucleophile + electrophile + relay (it used to be the relay alone, which was wrong for charged links)."""
    nu, el, _, sh = B.REACTIONS[name]
    return sum(Chem.GetFormalCharge(Chem.MolFromSmiles(x)) for x in (nu, el, B.SHUTTLE[sh] if sh else None) if x)


def separated_G(name):
    """G of the separated reactants (kJ/mol, 1 M, NH3 at 240 K). Raises if any stored energy is missing."""
    import analyze
    nu, el, _, sh = B.REACTIONS[name]; Gsep = 0.0
    def nh3():
        g = analyze.G_solvent("NH3")
        if g is None: raise RuntimeError("G_solvent('NH3') is None: solvolysis gas/PCM energy files for NH3 are missing")
        return g
    for s in [x for x in (nu, el) if x]:
        if Chem.GetFormalCharge(Chem.MolFromSmiles(s)):   # the solvolysis cache holds neutral species only
            Gsep += cat_G(s); continue
        g = nh3() if s == "N" else analyze.G_solute(s, "NH3")
        if g is None:   # link-chemistry species: same composite stored by solvolysis/run (linkchem.py)
            d = analyze.load(s); gk = min(d["G_rrho"], key=lambda k: abs(float(k) - B.T))
            g = (d["E_gas"] + d["E_d3"] + d["dG_pcm_svp"]["NH3"] + d["G_rrho"][gk]) * B.H2KJ + B.R * B.T * math.log(0.0831446 * B.T)
        Gsep += g
    if sh == 1:
        Gsep += nh3()
    elif sh >= 2:
        Gsep += cat_G(B.SHUTTLE[sh])     # catalyst at 1 M
    return Gsep


def downhill(name, syms, X, H, wd, step=0.25):
    """Push the TS both ways along its imaginary DFT mode, relax each side in xTB and say what it became.
    A TS for this reaction must give the reactants on one side. The other side may be the product or an intermediate."""
    from pyscf.data import elements as E
    nu, el, kind, sh = B.REACTIONS[name]; rmol, pmol, (a, b), form, brk = B.build(nu, el, kind, sh)
    heavy = lambda m: {tuple(sorted((q.GetBeginAtomIdx(), q.GetEndAtomIdx()))) for q in m.GetBonds()
                       if "H" not in (q.GetBeginAtom().GetSymbol(), q.GetEndAtom().GetSymbol())}
    R, P = heavy(rmol), heavy(pmol)
    m = np.repeat([E.MASSES[E.charge(s)] for s in syms], 3) ** -.5
    v = (np.linalg.eigh(.5 * (H + H.T) * np.outer(m, m))[1][:, 0] * m).reshape(-1, 3); v /= np.linalg.norm(v, axis=1).max()
    open(os.path.join(wd, "lb.inp"), "w").write("$opt\n engine=lbfgs\n$end\n"); out = {}
    for sgn, t in ((1, "dplus"), (-1, "dminus")):
        f = os.path.join(wd, t + ".xtbopt.xyz")
        if os.path.exists(f): os.remove(f)
        B.write_xyz(os.path.join(wd, t + "0.xyz"), syms, np.asarray(X) + sgn * step * v)
        B.xtb(f"{t}0.xyz --opt --input lb.inp --namespace {t}", wd)
        if not os.path.exists(f): out[t] = "xtb failed"; continue
        Y = B.read_xyz(f)[1]; D = np.linalg.norm(Y[:, None] - Y[None], axis=2); n = len(syms)
        now = {(i, j) for i in range(n) for j in range(i + 1, n) if "H" not in (syms[i], syms[j]) and D[i, j] < 1.3 * (RCOV[syms[i]] + RCOV[syms[j]])}
        nm = lambda q: [f"{syms[i]}{i}-{syms[j]}{j}" for i, j in sorted(q)]
        out[t] = "reactant" if now == R else "product" if now == P else f"other: +{nm(now - R)} -{nm(R - now)}"
        hc = lambda bonds: {f"{syms[i]}{i}": k for i in range(n) if syms[i] in "NOS" for k in [sum(1 for j in range(n) if syms[j] == "H" and bonds(i, j))]}
        rh = {tuple(sorted((q.GetBeginAtomIdx(), q.GetEndAtomIdx()))) for q in rmol.GetBonds()}
        h0, h1 = hc(lambda i, j: tuple(sorted((i, j))) in rh), hc(lambda i, j: D[i, j] < 1.25)
        out[t + "_H_changes"] = {k: f"{h0[k]}->{h1[k]}" for k in h0 if h0[k] != h1[k]}
    out["connects_reactant"] = "reactant" in (out["dplus"], out["dminus"]) and out["dplus"] != out["dminus"]
    return out


def run(name):
    out = os.path.join(OUT, name + ".json")
    if os.path.exists(out):
        return name + " cached"
    t0 = time.time()
    B.CHARGE = total_charge(name)
    wd = os.path.join(B.HERE, "work_tsopt", name); os.makedirs(wd, exist_ok=True)
    ion = B.REACTIONS[name][2].startswith("sn2:")   # gas-phase xTB cannot hold the ion pair: use its polar ALPB solvent for the search
    B.SOLV = " --alpb acetonitrile" if ion else ""
    Gsep = separated_G(name)           # first, so that missing energies stop the job now and not after days
    tsx = os.path.join(wd, "ts_dft.xyz")
    if os.path.exists(tsx):            # resume: DFT TS already optimised (e.g. a crash in the final single points)
        nu, el, _, sh = B.REACTIONS[name]; k, scan = -1, [0.0]
        syms_t, Xt, _ = B.read_xyz(tsx)
    else:
        if os.path.exists(os.path.join(wd, "ts_guess.xyz")):   # restart: the guess is fixed, no new scan
            nu, el, _, sh = B.REACTIONS[name]; k, scan = -1, [0.0]; sy = Xg = None
            if os.path.exists(os.path.join(wd, "scan.json")):
                d = json.load(open(os.path.join(wd, "scan.json"))); k, scan = d["k"], d["scan"]
        else:
            syms_r, Xr, k, scan, (nu, el, sh) = soft_scan(name, wd)
            sy, Xg, _ = B.read_xyz(os.path.join(wd, f"s{k}.xtbopt.xyz"))
        syms_t, Xt, log = ts_dft(sy, Xg, wd, name=name)
        B.write_xyz(tsx, syms_t, Xt)
    B.SOLV = ""                        # RRHO as for every other species
    ts = B.dft_points(syms_t, Xt, B.EPS_NH3)
    Gt, hout = B.g_rrho(wd, "ts_dft.xyz", "tsh")
    corr = B.R * B.T * math.log(0.0831446 * B.T)
    G_ts = (ts["E_tz"] + ts["E_d3"] + ts["dG_pcm"] + Gt) * B.H2KJ + corr
    dG = G_ts - Gsep
    vf = os.path.join(wd, "verdict.json"); verdict = json.load(open(vf)) if os.path.exists(vf) else None
    res = dict(name=name, dG_act=dG, valid=verdict and verdict["valid"], verdict=verdict, path=path_check(name, syms_t, Xt), xtb_scan_kcal=[(e - scan[0]) * 627.5095 for e in scan], ts_step=k,
               xtb_imag_at_ts=len(re.findall(r"significant imaginary", hout)),
               dft_imag=open(os.path.join(wd, "dft_nimag.txt")).read() if os.path.exists(os.path.join(wd, "dft_nimag.txt")) else None, sec=time.time() - t0,
               k_240K_per_s_at_1M=(1.380649e-23 * B.T / 6.62607015e-34) * math.exp(-dG / (B.R * B.T)))
    if not res["valid"]:   # never store a point that is not a proven barrier under the barrier's name
        res = {"NOT_A_BARRIER": "wrong number of imaginary modes, or the path does not start from the reactants",
               "dG_of_this_point_kJ": res.pop("dG_act"), **{k: v for k, v in res.items() if k != "k_240K_per_s_at_1M"}}
        json.dump(res, open(out, "w"), indent=1); return f"{name}: NOT A BARRIER, energy of this point {dG:.0f} kJ/mol"
    json.dump(res, open(out, "w"), indent=1)
    return f"{name}: dG_act = {dG:.0f} kJ/mol (1 M, 240 K) [{res['sec']:.0f}s]"


if __name__ == "__main__":
    for n in sys.argv[1:]:
        try:
            print(run(n), flush=True)
        except Exception as e:
            import traceback; traceback.print_exc()
            print("FAILED", n, repr(e), flush=True)
    print("ALLDONE", flush=True)
