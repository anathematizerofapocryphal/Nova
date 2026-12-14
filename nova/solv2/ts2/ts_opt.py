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
        X = np.load(os.path.join(d, "X.npy"))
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
                Y = Xb.copy(); Y[i] += sg * h; np.save(f, grad(Y))
            g.append(np.load(f))
        H[i] = (g[0] - g[1]) / (2 * h)
    return 0.5 * (H + H.T)


def n_imag(syms, H, thr=50.0):
    """Imaginary modes below -thr cm-1 from the mass-weighted Hessian (translations/rotations fall inside +-thr)."""
    from pyscf.data import elements
    m = np.repeat([elements.MASSES[elements.charge(s)] for s in syms], 3)
    w = np.linalg.eigvalsh(H / np.sqrt(np.outer(m, m)))
    f = np.sign(w) * np.sqrt(np.abs(w)) * 5140.487
    return int((f < -thr).sum()), sorted(f)[:3]


def ts_dft(syms, X, wd):
    """Checkpointed: initial FD Hessian per displacement; geomeTRIC writes every step to geomeTRIC_optim.xyz and a
    restart continues from its last frame with the saved Hessian; the final Hessian is FD-checkpointed too."""
    from pyscf.geomopt.geometric_solver import optimize
    log = os.path.join(wd, "geomeTRIC"); traj = log + "_optim.xyz"; h0 = os.path.join(wd, "hess0.txt")
    if os.path.exists(os.path.join(wd, "fd_0", "X.npy")):
        X = np.load(os.path.join(wd, "fd_0", "X.npy"))
    if not os.path.exists(h0):
        np.savetxt(h0, fd_hessian(syms, X, wd, "0"))
    done = os.path.join(wd, "ts_opt_done.xyz")
    if os.path.exists(done):                                  # optimisation finished before a restart
        syms_t, Xt, _ = B.read_xyz(done)
        ni, low = n_imag(syms_t, fd_hessian(syms_t, Xt, wd, "final"))
        txt = f"final FD Hessian: {ni} imaginary modes (< -50 cm-1); lowest {[round(x) for x in low]} cm-1"
        open(os.path.join(wd, "ts_check.txt"), "w").write(txt)
        return syms_t, np.array(Xt), txt
    k = 0
    while os.path.exists(f"{traj}.part{k}"):
        k += 1
    if os.path.exists(traj):                                  # resume: archive the trajectory, start from its last frame
        os.rename(traj, f"{traj}.part{k}")
    parts = [f"{traj}.part{i}" for i in range(k + 1) if os.path.exists(f"{traj}.part{i}")]
    if parts:
        L = open(parts[-1]).read().strip().splitlines(); n = int(L[0]); fr = L[-n:]
        syms = [l.split()[0] for l in fr]; X = np.array([[float(v) for v in l.split()[1:4]] for l in fr])
    mf = _mf(syms, X, wd)
    mol_ts = optimize(mf, transition=True, hessian="file:" + h0, maxsteps=80, prefix=log)
    Xt = mol_ts.atom_coords(unit="Angstrom")
    syms_t = [mol_ts.atom_symbol(i) for i in range(mol_ts.natm)]
    B.write_xyz(done, syms_t, Xt)
    ni, low = n_imag(syms_t, fd_hessian(syms_t, Xt, wd, "final"))
    txt = f"final FD Hessian: {ni} imaginary modes (< -50 cm-1); lowest {[round(x) for x in low]} cm-1"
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
    if os.path.exists(tsx):            # resume: DFT TS already optimised (e.g. a crash in the final single points)
        nu, el, _, sh = B.REACTIONS[name]; k, scan = -1, [0.0]
        syms_t, Xt, _ = B.read_xyz(tsx)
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
    res = dict(name=name, dG_act=dG, ts_check=open(os.path.join(wd, 'ts_check.txt')).read() if os.path.exists(os.path.join(wd, 'ts_check.txt')) else None, xtb_scan_kcal=[(e - scan[0]) * 627.5095 for e in scan], ts_step=k,
               xtb_imag_at_ts=len(re.findall(r"significant imaginary", hout)), sec=time.time() - t0,
               k_240K_per_s_at_1M=(1.380649e-23 * B.T / 6.62607015e-34) * math.exp(-dG / (B.R * B.T)))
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
