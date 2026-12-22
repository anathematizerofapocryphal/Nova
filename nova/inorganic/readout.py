"""Cation -> ligand selectivity table ("codon table" for surface readout of a cation-pattern gene).

Reaction in liquid NH3 (240 K):  [M(NH3)n]^z + L  ->  [M(NH3)(n-1)L]^(z+q) + NH3(solvent)
Fidelity quantity: double difference  ddG(M, L) = dG(M, L) - dG(Mg, L)   (cancels most ligand-only PCM error)
Protocol: GFN2-xTB geometry (ALPB acetonitrile as a polar aprotic proxy for NH3), xTB RRHO at 240 K,
          M06-2X/def2-TZVP gas + IEF-PCM(eps 22.4, def2-SVP) solvation; 1 M standard state, NH3 as pure liquid.
Usage: python readout.py WORKER NWORKERS     (each species saved as readout/<name>.json; reruns skip finished ones)
"""
import json, os, sys, time, re, subprocess
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

XTB = "/tmp/claude-0/s/494505667444/scratchpad/tools/xtb-dist/bin/xtb"
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "readout"); os.makedirs(OUT, exist_ok=True)
T, EPS, HART = 240.0, 22.4, 2625.4996
# metal: (charge, unpaired electrons, coordination number, M-L start distance)
METALS = {"Mg": (2, 0, 6, 2.15), "Al": (3, 0, 6, 1.95), "Zn": (2, 0, 4, 2.05), "Fe": (2, 4, 6, 2.20),
          "Cu": (1, 0, 2, 1.95), "Ca": (2, 0, 6, 2.45), "Na": (1, 0, 6, 2.45),
          "Cu2": (2, 1, 4, 1.98),
          "Ni": (2, 2, 6, 2.12), "Co": (2, 3, 6, 2.17), "Mn": (2, 5, 6, 2.25)}   # 22 Dec trace metals, high-spin M(II) hexaammines   # Cu(II) d9 doublet, square planar tetraammine parent: redox-switch test (10 Dec)
# ligand: (SMILES, donor atom index in the SMILES heavy-atom order, charge)
LIGANDS = {"NH3": ("N", 0, 0), "MeNH2": ("CN", 1, 0), "imidazole": ("c1c[nH]cn1", 4, 0), "H2O": ("O", 0, 0),
           "acetate": ("CC(=O)[O-]", 3, -1), "MeS-": ("C[S-]", 1, -1), "HS-": ("[SH-]", 0, -1),
           "Cl-": ("[Cl-]", 0, -1), "CN-": ("[C-]#N", 0, -1),
           # release-switch test (10 Dec): protonated letters (bind through S / carbonyl O) and the proton donor NH4+
           "MeSH": ("CS", 1, 0), "AcOH": ("CC(=O)O", 2, 0), "NH4+": ("[NH4+]", 0, 1),
           # NH3 carrier-letter set from cellmodels screen round 2 (15 Dec); Me3P/Me3N controls; cyclopentane has no
           # donor (C placed toward the metal; expected UNBOUND = reads as "none", by shape/sterics only)
           "Me2S": ("CSC", 1, 0), "MeOtBu": ("COC(C)(C)C", 1, 0), "Me2NEt": ("CN(C)CC", 1, 0),
           "cyclopentyl": ("C1CCCC1", 0, 0), "Me3P": ("CP(C)C", 1, 0), "Me3N": ("CN(C)C", 1, 0)}
NEWL = ["Me2S", "MeOtBu", "Me2NEt", "cyclopentyl", "Me3N", "Me3P"]
NEWM = ["Mg", "Zn", "Cu", "Ca", "Al", "Na"]
ORDER_M = ["Mg", "Zn", "Al", "Fe", "Cu", "Ca", "Na"]
ORDER_L = ["acetate", "MeS-", "imidazole", "HS-", "MeNH2", "CN-", "Cl-", "H2O"]


def frag(lig):
    smi, d, q = LIGANDS[lig]
    m = Chem.AddHs(Chem.MolFromSmiles(smi))
    if m.GetNumAtoms() > 1:
        AllChem.EmbedMolecule(m, randomSeed=7); AllChem.MMFFOptimizeMolecule(m)
        X = m.GetConformer().GetPositions()
    else:
        X = np.zeros((1, 3))
    syms = [a.GetSymbol() for a in m.GetAtoms()]
    X = X - X[d]
    nb = [n.GetIdx() for n in m.GetAtomWithIdx(d).GetNeighbors()]
    lp = -sum(X[i] / np.linalg.norm(X[i]) for i in nb) if nb else np.array([0, 0, 1.0])
    lp = lp / np.linalg.norm(lp)
    return syms, X, lp, d, q


def rot_to(a, b):
    """rotation matrix taking unit vector a onto unit vector b"""
    v = np.cross(a, b); c = float(np.dot(a, b))
    if np.linalg.norm(v) < 1e-8:
        return np.eye(3) if c > 0 else -np.eye(3) + 2 * np.outer(np.array([1.0, 0, 0]), [1.0, 0, 0]) if abs(a[0]) < 0.9 else np.diag([-1.0, 1, -1])
    vx = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
    return np.eye(3) + vx + vx @ vx / (1 + c)


def dirs(n):
    if n == 6: return [np.array(v, float) for v in [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]]
    if n == 4: return [np.array(v, float) / np.sqrt(3) for v in [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]]
    if n == 2: return [np.array([0, 0, 1.0]), np.array([0, 0, -1.0])]


def complex_geom(M, lig):
    q0, upe, cn, r = METALS[M]
    syms, X, q = [M.rstrip("0123456789")], [np.zeros(3)], q0
    D = dirs(cn) if M != "Cu2" else [np.array(v, float) for v in [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0)]]
    for k, dv in enumerate(D):
        name = lig if (k == 0 and lig) else "NH3"
        s, F, lp, d, ql = frag(name)
        R = rot_to(lp, -dv)                 # lone pair points at the metal
        rr = r + (0.25 if s[d] in ("S", "Cl", "P") else 0.0) + (0.6 if name == "cyclopentyl" else 0.0)
        F = (R @ F.T).T + dv * rr
        syms += s; X += list(F); q += ql
    return syms, np.array(X), q, upe


def xtb(args, wd):
    env = dict(os.environ, OMP_NUM_THREADS="1", OMP_STACKSIZE="2G")
    return subprocess.run(f"ulimit -s unlimited; {XTB} {args}", shell=True, cwd=wd, env=env,
                          capture_output=True, text=True).stdout


def wxyz(p, syms, X):
    open(p, "w").write(f"{len(syms)}\n\n" + "".join(f"{s} {x:.6f} {y:.6f} {z:.6f}\n" for s, (x, y, z) in zip(syms, X)))


def rxyz(p):
    L = open(p).read().split("\n"); n = int(L[0])
    a = [l.split() for l in L[2:2 + n]]
    return [x[0] for x in a], np.array([[float(v) for v in x[1:4]] for x in a])


def chk_ok(path):
    """True only if the chkfile holds orbitals: a run killed before its first SCF cycle leaves one without (22 Dec)."""
    from pyscf import lib
    try: return lib.chkfile.load(path, "scf/mo_coeff") is not None
    except Exception: return False


def dft(syms, X, q, upe, wd=None):
    """wd given: checkpointing (15 Dec). Each finished SCF is stored in wd/stage.json; a running SCF writes
    wd/<key>.chk every cycle and is restarted from it (init_guess='chk')."""
    from pyscf import gto, dft as D, lib
    lib.num_threads(1)
    at = "\n".join(f"{s} {x} {y} {z}" for s, (x, y, z) in zip(syms, X))
    sp = os.path.join(wd, "stage.json") if wd else None
    def scf(basis, pcm=False, guess=None):
        key = basis + (f"_pcm{EPS:.1f}" if pcm else "")
        st = json.load(open(sp)) if sp and os.path.exists(sp) else {}
        if key in st: return st[key][0], st[key][1]
        mol = gto.M(atom=at, basis=basis, charge=q, spin=upe, verbose=0)
        mf = (D.UKS(mol) if upe else D.RKS(mol)).density_fit(); mf.xc = "m062x"; mf.conv_tol = 1e-8
        mf.grids.level = 4; mf.max_cycle = 200
        if pcm:
            mf = mf.PCM(); mf.with_solvent.method = "IEF-PCM"; mf.with_solvent.eps = EPS
        if wd:
            mf.chkfile = os.path.join(wd, key + ".chk")
            if chk_ok(mf.chkfile): mf.init_guess = "chk"
        dm0 = None
        if guess and wd and not chk_ok(mf.chkfile) and chk_ok(os.path.join(wd, guess)): dm0 = mf.init_guess_by_chkfile(os.path.join(wd, guess))
        e = float(mf.kernel(dm0))
        if not mf.converged:
            mf = mf.newton(); e = float(mf.kernel())
        if sp:
            st = json.load(open(sp)) if os.path.exists(sp) else {}
            st[key] = [e, bool(mf.converged)]; json.dump(st, open(sp, "w"))
        return e, bool(mf.converged)
    if wd and upe and syms[0] in ("Fe", "Co"):   # 22 Dec: one d state for all three SCFs (see readout2/fe_recheck.py)
        es, c2 = scf("def2-svp"); ep, c3 = scf("def2-svp", True, "def2-svp.chk"); etz, c1 = scf("def2-tzvp", False, "def2-svp.chk")
        return dict(E_tz=etz, dG_pcm=ep - es, conv=c1 and c2 and c3)
    etz, c1 = scf("def2-tzvp"); es, c2 = scf("def2-svp"); ep, c3 = scf("def2-svp", True)
    return dict(E_tz=etz, dG_pcm=ep - es, conv=c1 and c2 and c3)


def species(name):
    """name: 'L:<lig>' free ligand, or 'C:<M>:<lig>' complex (lig 'NH3' = parent ammine)"""
    fn = os.path.join(OUT, name.replace(":", "_") + ".json")
    if os.path.exists(fn):
        return
    t0 = time.time(); wd = os.path.join(OUT, "w_" + name.replace(":", "_")); os.makedirs(wd, exist_ok=True)
    if name.startswith("L:"):
        s, X, lp, d, q = frag(name[2:]); upe = 0
    else:
        _, M, lig = name.split(":"); s, X, q, upe = complex_geom(M, lig)
    wxyz(os.path.join(wd, "s.xyz"), s, X)
    extra = f"--chrg {q} --uhf {upe} --alpb acetonitrile"
    if len(s) > 1:
        open(os.path.join(wd, "o.inp"), "w").write("$opt\n engine=lbfgs\n maxcycle=800\n$end\n")
        if not os.path.exists(os.path.join(wd, "o.xtbopt.xyz")):          # finished xTB stages are kept (restart)
            xtb(f"s.xyz --opt tight --input o.inp {extra} --namespace o", wd)
        s, X = rxyz(os.path.join(wd, "o.xtbopt.xyz"))
        open(os.path.join(wd, "t.inp"), "w").write(f"$thermo\n temp={T:.2f}\n$end\n")
        hf = os.path.join(wd, "hess.out")
        if os.path.exists(hf): out = open(hf).read()
        else:
            out = xtb(f"o.xtbopt.xyz --hess --input t.inp {extra} --namespace h", wd); open(hf, "w").write(out)
        G = None
        for line in out.splitlines():
            p = line.split()
            if len(p) >= 5 and p[0] == f"{T:.2f}":
                G = float(p[4])
        nimag = 0
        m = re.search(r"# imaginary freq\.\s+(\d+)", out)
        if m: nimag = int(m.group(1))
    else:
        G, nimag = 0.0, 0
    # check the ligand stayed bound (complexes): donor-to-metal distance
    bound = None
    if name.startswith("C:") and lig != "NH3":
        sm, Fx, lp, d, _ = frag(lig)
        dd = np.linalg.norm(X[1 + d] - X[0]); bound = float(dd)
    cn_now = None
    if name.startswith("C:"):
        r = np.linalg.norm(X[1:] - X[0], axis=1)
        cn_now = int(sum((r < 2.9) & np.array([a not in ("H", "C") for a in s[1:]])))
    e = dft(s, X, q, upe, wd)
    G_rrho = G if G is not None else float("nan")
    Gtot = (e["E_tz"] + e["dG_pcm"] + G_rrho) * HART      # kJ/mol, 1 atm gas RRHO -> conversion added in analysis
    json.dump(dict(name=name, charge=q, upe=upe, nimag=nimag, donor_M_dist=bound, cn_now=cn_now,
                   G_rrho=G_rrho, **e, G=Gtot, sec=time.time() - t0, syms=s, X=X.tolist()), open(fn, "w"), indent=1)
    print(f"{name}: done {time.time()-t0:.0f}s conv={e['conv']} nimag={nimag} donor-M={bound} CN={cn_now}", flush=True)


def jobs():
    J = ["L:NH3"] + [f"L:{l}" for l in ORDER_L]
    J += [f"C:{M}:NH3" for M in ORDER_M]            # parents first, then ligand-major so the key rows fill first
    for l in ORDER_L:
        J += [f"C:{M}:{l}" for M in ORDER_M if M != "Fe"]
    J += [f"C:Fe:{l}" for l in ORDER_L]             # open-shell Fe is ~10x slower: last (reordered 19:30 UTC)
    return J


if __name__ == "__main__":
    w, n = int(sys.argv[1]), int(sys.argv[2])
    for i, j in enumerate(jobs()):
        if i % n == w:
            try:
                species(j)
            except Exception as ex:
                print(f"{j}: FAILED {ex!r}", flush=True)
    print("ALLDONE", flush=True)
