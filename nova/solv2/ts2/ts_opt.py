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


def soft_scan(name, wd):
    nu, el, kind, sh = B.REACTIONS[name]
    rmol, pmol, (a, b), form, brk = B.build(nu, el, kind, sh)
    syms, X = B.embed(rmol, 3)
    B.write_xyz(os.path.join(wd, "r0.xyz"), syms, X)
    open(os.path.join(wd, "lb.inp"), "w").write("$opt\n engine=lbfgs\n$end\n")
    # pre-reactive complex: Nu...C 2.9 A, and each proton already H-bonded to where it is going (cyclic relay)
    pre = [(a, b, 2.9)] + [(i, j, 1.95) for i, j, _ in form[1:]]
    cons = "".join(f" distance: {i+1}, {j+1}, {d}\n" for i, j, d in pre)
    open(os.path.join(wd, "c.inp"), "w").write("$constrain\n force constant=0.5\n" + cons + "$end\n$opt\n engine=lbfgs\n$end\n")
    B.xtb("r0.xyz --opt --input c.inp --namespace rc", wd)
    B.xtb("rc.xtbopt.xyz --opt --input c.inp --namespace r", wd)   # second pass, still restrained
    syms_r, Xr, _ = B.read_xyz(os.path.join(wd, "r.xtbopt.xyz"))
    cons = "".join(f" distance: {i+1}, {j+1}, {d}\n" for i, j, d in form) + "".join(f" distance: {i+1}, {j+1}, 2.6\n" for i, j in brk)
    open(os.path.join(wd, "pc.inp"), "w").write("$constrain\n force constant=1.0\n" + cons + "$end\n$opt\n engine=lbfgs\n$end\n")
    B.xtb("r.xtbopt.xyz --opt --input pc.inp --namespace pc", wd)
    B.xtb("pc.xtbopt.xyz --opt tight --input lb.inp --namespace p", wd)
    _, Xp, _ = B.read_xyz(os.path.join(wd, "p.xtbopt.xyz"))
    pairs = [(i, j) for i, j, _ in form] + list(brk)
    d_r = [float(np.linalg.norm(Xr[i] - Xr[j])) for i, j in pairs]
    d_p = [float(np.linalg.norm(Xp[i] - Xp[j])) for i, j in pairs]
    prev, scan, N = "r.xtbopt.xyz", [], 20
    for k in range(N + 1):
        f = k / N
        cons = "".join(f" distance: {i+1}, {j+1}, {dr + f*(dp-dr):.4f}\n" for (i, j), dr, dp in zip(pairs, d_r, d_p))
        open(os.path.join(wd, f"s{k}.inp"), "w").write("$constrain\n force constant=0.3\n" + cons + "$end\n$opt\n engine=lbfgs\n$end\n")
        B.xtb(f"{prev} --opt --input s{k}.inp --namespace s{k}", wd)
        prev = f"s{k}.xtbopt.xyz"
        # energy without the restraint penalty: single point
        o = B.xtb(f"{prev} --sp --namespace e{k}", wd)
        scan.append(float(re.findall(r"TOTAL ENERGY\s+(-?\d+\.\d+)", o)[-1]))
    k = int(np.argmax(scan))
    return syms_r, Xr, k, scan, (nu, el, sh)


def _mf(syms, X, wd):
    from pyscf import gto, dft, lib
    lib.num_threads(1)
    mol = gto.M(atom=[(s, tuple(x)) for s, x in zip(syms, X)], basis="def2-svp", charge=B.CHARGE, verbose=0)
    mf = dft.RKS(mol).density_fit(); mf.xc = "b3lyp"; mf.disp = "d3bj"; mf.conv_tol = 1e-9; mf.max_cycle = 300; mf.diis_space = 12; mf.level_shift = 0.1
    mf.chkfile = os.path.join(wd, "scf.chk")                   # checkpoint: SCF guess survives a restart
    if os.path.exists(mf.chkfile):
        mf.init_guess = "chk"
    mf = mf.PCM(); mf.with_solvent.method = "IEF-PCM"; mf.with_solvent.eps = B.EPS_NH3
    return mf


def fd_hessian(syms, X, wd, tag, h=1e-3):
    """Cartesian FD Hessian (Hartree/Bohr^2); every displacement gradient saved, done ones skipped on restart."""
    d = os.path.join(wd, "fd_" + tag); os.makedirs(d, exist_ok=True)
    if os.path.exists(os.path.join(d, "X.npy")):            # the reference geometry is fixed at the first call
        X0 = np.load(os.path.join(d, "X.npy"))
        if X0.shape != np.shape(X) or np.abs(X0 - np.array(X, float)).max() > 1e-5:
            raise RuntimeError(f"{d}: saved gradients belong to another geometry")
        X = X0
    else:
        np.save(os.path.join(d, "X.npy"), np.array(X, float))
    Xb = np.array(X, float).reshape(-1) / 0.52917721092; n = len(Xb)
    def grad(Y):
        mf = _mf(syms, Y.reshape(-1, 3) * 0.52917721092, wd); mf.kernel()
        return mf.nuc_grad_method().kernel().reshape(-1)
    H = np.zeros((n, n))
    for i in range(n):
        g = []
        for sg in (1, -1):
            f = os.path.join(d, f"{i:03d}{'p' if sg > 0 else 'm'}.npy")
            if not os.path.exists(f):
                Y = Xb.copy(); Y[i] += sg * h
                np.save(f[:-4] + ".tmp.npy", grad(Y)); os.replace(f[:-4] + ".tmp.npy", f)
            g.append(np.load(f))
        H[i] = (g[0] - g[1]) / (2 * h)
    return 0.5 * (H + H.T)


def n_imag(syms, X, H, thr=50.0):
    """Imaginary modes below -thr cm-1, translations and rotations projected out (pyscf thermo)."""
    from pyscf import gto
    from pyscf.hessian import thermo
    mol = gto.M(atom=[(a, tuple(x)) for a, x in zip(syms, X)], basis="sto-3g", charge=B.CHARGE, spin=None, verbose=0)
    n = len(syms)
    f = np.asarray(thermo.harmonic_analysis(mol, H.reshape(n, 3, n, 3).transpose(0, 2, 1, 3))["freq_wavenumber"])
    cm = np.where(np.abs(f.imag) > 1e-6, -np.abs(f.imag), f.real) if np.iscomplexobj(f) else f
    return int((cm < -thr).sum()), [round(float(v)) for v in sorted(cm)[:3]]


def last_frame(p):
    L = open(p).read().strip().splitlines(); n = int(L[0]); fr = L[-n:]
    return [l.split()[0] for l in fr], np.array([[float(v) for v in l.split()[1:4]] for l in fr])


def ts_dft(syms, X, wd, rounds=6, maxsteps=80):
    """TS search in rounds; each starts with a fresh FD Hessian. Only a CONVERGED geometry (ts_conv.xyz) gets the
    final check. Round 0 of the 15-16 Dec runs stopped unconverged at 80 steps (ts_opt_done.xyz): that geometry and
    its complete FD Hessian (fd_final) are the start of round 1. Resumes from the last trajectory frame."""
    from pyscf.geomopt import geometric_solver as GS
    from pyscf.geomopt.geometric_solver import kernel
    GS._make_hessian = lambda scanner, opt, tmp: opt   # pyscf recomputes and OVERWRITES "file:" Hessians; use ours as given
    fin = os.path.join(wd, "ts_conv.xyz"); old = os.path.join(wd, "ts_opt_done.xyz")
    for r in range(1 if os.path.exists(old) else 0, rounds):
        if os.path.exists(fin):
            break
        nxt = os.path.join(wd, f"ts_round{r + 1}.xyz")
        if os.path.exists(nxt):
            continue
        start = {0: os.path.join(wd, "ts_guess.xyz"), 1: old if os.path.exists(old) else os.path.join(wd, "ts_round1.xyz")}.get(r, os.path.join(wd, f"ts_round{r}.xyz"))
        if not os.path.exists(start):
            B.write_xyz(start, syms, X)
        syms, X, _ = B.read_xyz(start); X = np.array(X)
        H = fd_hessian(syms, X, wd, "final" if start == old else f"r{r}")
        h0 = os.path.join(wd, f"hess_r{r}.txt"); np.savetxt(h0, H)
        print(f"round {r}: start Hessian, imaginary modes", n_imag(syms, X, H), flush=True)
        log = os.path.join(wd, f"geo_r{r}"); traj = log + "_optim.xyz"; k = 0
        while os.path.exists(f"{traj}.part{k}"):
            k += 1
        if os.path.exists(traj):
            os.rename(traj, f"{traj}.part{k}"); k += 1
        s0, X0 = last_frame(f"{traj}.part{k - 1}") if k else (syms, X)
        ok, mt = kernel(_mf(s0, X0, wd), transition=True, hessian="file:" + h0, maxsteps=maxsteps, prefix=log)
        out = fin if ok else nxt
        B.write_xyz(out + ".tmp", [mt.atom_symbol(i) for i in range(mt.natm)], mt.atom_coords(unit="Angstrom")); os.replace(out + ".tmp", out)
        print(f"round {r}: TS search", "CONVERGED" if ok else "NOT converged", flush=True)
    if not os.path.exists(fin):
        raise RuntimeError(f"TS search not converged after {rounds} rounds")
    syms_t, Xt, _ = B.read_xyz(fin); Xt = np.array(Xt)
    ni, low = n_imag(syms_t, Xt, fd_hessian(syms_t, Xt, wd, "conv"))
    txt = f"converged; final FD Hessian: {ni} imaginary modes (< -50 cm-1, projected); lowest {low} cm-1"
    open(os.path.join(wd, "ts_check.txt"), "w").write(txt)
    return syms_t, Xt, txt


def cat_G(smi):
    """Composite G (kJ/mol, 1 M, PCM NH3, 240 K) of a cationic relay catalyst, same level as the solvolysis cache."""
    from rdkit import Chem
    from rdkit.Chem import AllChem
    p = os.path.join(OUT, "cat_" + re.sub(r"[^A-Za-z0-9]", "_", smi) + ".json")
    if os.path.exists(p):
        return json.load(open(p))["G"]
    wd = os.path.join(B.HERE, "work_tsopt", "cat_" + re.sub(r"[^A-Za-z0-9]", "_", smi)); os.makedirs(wd, exist_ok=True)
    m = Chem.AddHs(Chem.MolFromSmiles(smi)); AllChem.EmbedMolecule(m, randomSeed=7); AllChem.MMFFOptimizeMolecule(m)
    B.write_xyz(os.path.join(wd, "c0.xyz"), [a.GetSymbol() for a in m.GetAtoms()], m.GetConformer().GetPositions())
    old = B.CHARGE; B.CHARGE = Chem.GetFormalCharge(m)
    B.xtb("c0.xyz --opt tight --namespace c", wd)
    sy, X, _ = B.read_xyz(os.path.join(wd, "c.xtbopt.xyz"))
    d = B.dft_points(sy, X, B.EPS_NH3); Gr, _ = B.g_rrho(wd, "c.xtbopt.xyz", "ch")
    B.CHARGE = old
    G = (d["E_tz"] + d["E_d3"] + d["dG_pcm"] + Gr) * B.H2KJ + B.R * B.T * math.log(0.0831446 * B.T)
    json.dump(dict(smi=smi, G=G, **d, G_rrho=Gr), open(p, "w"), indent=1)
    return G


def run(name):
    out = os.path.join(OUT, name + ".json")
    if os.path.exists(out):
        return name + " cached"
    t0 = time.time()
    B.CHARGE = Chem.GetFormalCharge(Chem.MolFromSmiles(B.SHUTTLE[B.REACTIONS[name][3]])) if B.REACTIONS[name][3] else 0
    wd = os.path.join(B.HERE, "work_tsopt", name); os.makedirs(wd, exist_ok=True)
    tsx = os.path.join(wd, "ts_dft.xyz")
    od = os.path.join(wd, "ts_opt_done.xyz")
    if os.path.exists(od):             # continue the search from the saved geometry (soft scan already used)
        nu, el, _, sh = B.REACTIONS[name]; k, scan = -1, [0.0]
        so, Xo, _ = B.read_xyz(od)
        syms_t, Xt, log = ts_dft(so, np.array(Xo), wd)
        B.write_xyz(tsx, syms_t, Xt)
    else:
        syms_r, Xr, k, scan, (nu, el, sh) = soft_scan(name, wd)
        sy, Xg, _ = B.read_xyz(os.path.join(wd, f"s{k}.xtbopt.xyz"))
        syms_t, Xt, log = ts_dft(sy, Xg, wd)
        B.write_xyz(tsx, syms_t, Xt)
    ts = B.dft_points(syms_t, Xt, B.EPS_NH3)
    Gt, hout = B.g_rrho(wd, "ts_dft.xyz", "tsh")
    import analyze
    Gsep = 0.0
    for s in [nu, el]:
        g = analyze.G_solvent(B.SOLV) if s == B.SOLVENTS[B.SOLV][0] else analyze.G_solute(s, B.SOLV)
        if g is None:   # link-chemistry species: same composite stored by solvolysis/run (linkchem.py)
            d = analyze.load(s); gk = min(d["G_rrho"], key=lambda k: abs(float(k) - B.T))
            g = (d["E_gas"] + d["E_d3"] + d["dG_pcm_svp"][B.SOLV] + d["G_rrho"][gk]) * B.H2KJ + B.R * B.T * math.log(0.0831446 * B.T)
        Gsep += g
    if sh == 1:
        Gsep += analyze.G_solvent(B.SOLV)
    elif sh >= 2:
        Gsep += cat_G(B.SHUTTLE[sh])     # catalyst at 1 M
    corr = B.R * B.T * math.log(0.0831446 * B.T)
    G_ts = (ts["E_tz"] + ts["E_d3"] + ts["dG_pcm"] + Gt) * B.H2KJ + corr
    dG = G_ts - Gsep
    res = dict(name=name, dG_act=dG, converged=True, T=B.T, ts_check=open(os.path.join(wd, 'ts_check.txt')).read() if os.path.exists(os.path.join(wd, 'ts_check.txt')) else None, xtb_scan_kcal=[(e - scan[0]) * 627.5095 for e in scan], ts_step=k,
               xtb_imag_at_ts=len(re.findall(r"significant imaginary", hout)), sec=time.time() - t0,
               k_per_s_at_1M=(1.380649e-23 * B.T / 6.62607015e-34) * math.exp(-dG / (B.R * B.T)))
    json.dump(res, open(out, "w"), indent=1)
    return f"{name}: dG_act = {dG:.0f} kJ/mol (1 M, {B.T:.0f} K) [{res['sec']:.0f}s]"


if __name__ == "__main__":
    for n in sys.argv[1:]:
        try:
            print(run(n), flush=True)
        except Exception as e:
            import traceback; traceback.print_exc()
            print("FAILED", n, repr(e), flush=True)
    print("ALLDONE", flush=True)
