"""Cluster-continuum protonation of each link in 100% H2SO4 (298 K, eps 100).
   L.H2SO4 + (H2SO4)2  ->  LH+.H2SO4 + HSO4-.H2SO4          (2 -> 2, atoms balanced)
Geometry: GFN2-xTB (ALPB water as the polar-medium proxy), 6 random starts per cluster, lowest E -> ohess (RRHO 298 K).
Energy: B3LYP-D3BJ/def2-TZVP gas + IEF-PCM(eps 100) delta from def2-SVP (same composite as the solvolysis table).
Calibration bases with known pK_BH+ (H0 of 100% H2SO4 = -12.0): H2O (-1.7), acetone (-7.2), nitrobenzene (-11.4);
expected dG = 2.303RT(H0 - pK_BH+) = -59, -27, -3 kJ/mol.  Site atom marked by map number 1.
Usage: python protonation.py [workers] | report"""
import os, sys, json, re, math, subprocess, hashlib, shutil
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from rdkit import Chem
from rdkit.Chem import AllChem

XTB = "/tmp/claude-0/s/494505667444/scratchpad/tools/xtb-dist/bin/xtb"
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "protonation"); WORK = os.path.join(HERE, "work", "prot")
os.makedirs(OUT, exist_ok=True); os.makedirs(WORK, exist_ok=True)
T, EPS, H2KJ, R = 298.15, 100.0, 2625.4996, 8.314462618e-3
ACID, HSO4 = "OS(=O)(=O)O", "[O-]S(=O)(=O)O"
BASES = {  # name: (neutral, [protonated variants]), site = map 1
    "aminoborane B-N":     ("C[NH:1]B(C)C", ["C[NH2+:1]B(C)C"]),
    "phosphoramidate P-N": ("CP(=[O:1])(OC)NC", ["C[P+]([OH:1])(OC)NC", "CP(=O)(OC)[NH2+:1]C"]),
    "phosphazene P=N-P":   ("CP(C)(C)=NP(C)(C)=[N:1]C", ["CP(C)(C)=NP(C)(C)=[NH+:1]C"]),
    "sulfamide S-N":       ("CNS(=[O:1])(=O)NC", ["CNS(=[OH+:1])(=O)NC", "CNS(=O)(=O)[NH2+:1]C"]),
    "thiazyl S=N":         ("C[N:1]=S=NC", ["C[NH+:1]=S=NC"]),
    "amide (control)":     ("CC(=[O:1])NC", ["CC(=[OH+:1])NC"]),
    "urea (control)":      ("CNC(=[O:1])NC", ["CNC(=[OH+:1])NC"]),
    "cal H2O (-59)":       ("[OH2:1]", ["[OH3+:1]"]),
    "cal acetone (-27)":   ("CC(=[O:1])C", ["CC(=[OH+:1])C"]),
    "cal PhNO2 (-3)":      ("[O-][N+](=[O:1])c1ccccc1", ["[O-][N+](=[OH+:1])c1ccccc1"]),
}
EMBED_ALT = {"C[N:1]=S=NC": "C[N-:1][S+]=NC", "C[NH+:1]=S=NC": "C[NH+:1][S-]=NC"}


def clusters():
    c = {(ACID, ACID): 0, (HSO4, ACID): -1}
    for n, (b, ps) in BASES.items():
        c[(b, ACID)] = 0
        c[(b,)] = 0            # bare base (PCM only) for the relative scheme
        for p in ps:
            c[(p, ACID)] = Chem.GetFormalCharge(Chem.MolFromSmiles(p))
    return c


def cid(fr): return hashlib.md5(".".join(fr).encode()).hexdigest()[:10]
def path(fr): return os.path.join(OUT, cid(fr) + ".json")


def rrot(rng):
    q = rng.normal(size=4); q /= np.linalg.norm(q); a, b, c, d = q
    return np.array([[a*a+b*b-c*c-d*d, 2*(b*c-a*d), 2*(b*d+a*c)], [2*(b*c+a*d), a*a-b*b+c*c-d*d, 2*(c*d-a*b)],
                     [2*(b*d-a*c), 2*(c*d+a*b), a*a-b*b-c*c+d*d]])


def frag(smi, seed):
    s = EMBED_ALT.get(smi, smi)
    m = Chem.MolFromSmiles(s, sanitize=False) if s != smi else Chem.MolFromSmiles(s)
    if s != smi:
        m.UpdatePropertyCache(strict=False)
    m = Chem.AddHs(m)
    if AllChem.EmbedMolecule(m, randomSeed=seed) < 0:
        AllChem.EmbedMolecule(m, randomSeed=seed, useRandomCoords=True)
    X = m.GetConformer().GetPositions()
    site = [a.GetIdx() for a in m.GetAtoms() if a.GetAtomMapNum() == 1]
    return [a.GetSymbol() for a in m.GetAtoms()], X, (site[0] if site else None)


def build(fr, seed):
    rng = np.random.default_rng(seed)
    el, X, site = frag(fr[0], seed); c0 = X.mean(0); X = X - c0
    els, Xs = list(el), [X]
    for f in fr[1:]:
        e2, Y, _ = frag(f, seed); Y = (rrot(rng) @ (Y - Y.mean(0)).T).T; r = np.linalg.norm(Y, axis=1).max()
        if site is not None:
            u = X[site] / (np.linalg.norm(X[site]) + 1e-6) + 0.6 * rng.normal(size=3); u /= np.linalg.norm(u)
            Y = Y + X[site] + u * (2.2 + r)
        else:
            u = rng.normal(size=3); u /= np.linalg.norm(u); Y = Y + u * (np.linalg.norm(X, axis=1).max() + r + 2.0)
        els += e2; Xs.append(Y)
    X = np.vstack(Xs)
    return f"{len(els)}\n\n" + "".join(f"{e} {x:.5f} {y:.5f} {z:.5f}\n" for e, (x, y, z) in zip(els, X)), site


def xtb_task(fr, q):
    p = path(fr)
    if os.path.exists(p):
        return json.load(open(p))
    wd = os.path.join(WORK, cid(fr)); os.makedirs(wd, exist_ok=True)
    env = dict(os.environ, OMP_NUM_THREADS="1"); best = None; site = None
    for seed in range(6):
        xyz, site = build(fr, 100 + seed); open(f"{wd}/s{seed}.xyz", "w").write(xyz)
        r = subprocess.run([XTB, f"s{seed}.xyz", "--opt", "tight", "--alpb", "water", "--chrg", str(q),
                            "--namespace", f"s{seed}"], cwd=wd, capture_output=True, text=True, env=env)
        m = re.findall(r"TOTAL ENERGY\s+(-?\d+\.\d+)", r.stdout)
        if m and os.path.exists(f"{wd}/s{seed}.xtbopt.xyz") and (best is None or float(m[-1]) < best[0]):
            best = (float(m[-1]), seed)
    open(f"{wd}/thermo.inp", "w").write(f"$thermo\n   temp={T:.2f}\n$end\n")
    r = subprocess.run([XTB, f"s{best[1]}.xtbopt.xyz", "--ohess", "tight", "--alpb", "water", "--chrg", str(q),
                        "--input", "thermo.inp", "--namespace", "h"], cwd=wd, capture_output=True, text=True, env=env)
    G = [float(l.split()[4]) for l in r.stdout.splitlines() if re.match(r"\s*298\.15\s", l) and len(l.split()) >= 5]
    geo = open(f"{wd}/h.xtbopt.xyz").read()
    L = [l.split() for l in geo.strip().splitlines()[2:]]
    X = np.array([[float(v) for v in l[1:]] for l in L])
    dH = None
    if site is not None:  # nearest H to the site atom: <1.15 A means the site carries a proton
        dH = float(min(np.linalg.norm(X[i] - X[site]) for i, l in enumerate(L) if l[0] == "H"))
    d = {"frags": list(fr), "charge": q, "xyz": geo, "G_rrho": G[-1], "E_xtb": best[0], "site_H": dH,
         "imag": "significant imaginary" in r.stdout}
    json.dump(d, open(p, "w")); shutil.rmtree(wd, ignore_errors=True); return d


def dft_task(fr, q):
    from pyscf import gto, dft, lib
    from pyscf.dispersion import dftd3
    lib.num_threads(1)
    d = json.load(open(path(fr)))
    if "dG_pcm" in d:
        return
    atoms = "\n".join(d["xyz"].strip().splitlines()[2:])
    def scf(basis, eps=None):
        mol = gto.M(atom=atoms, basis=basis, charge=q, verbose=0)
        mf = dft.RKS(mol).density_fit(); mf.xc = "b3lyp"; mf.conv_tol = 1e-9
        if eps:
            mf = mf.PCM(); mf.with_solvent.method = "IEF-PCM"; mf.with_solvent.eps = eps
        e = mf.kernel()
        if not mf.converged:
            mf = mf.newton(); e = mf.kernel()
        return float(e)
    for k, f in [("E_gas", lambda: scf("def2-tzvp")), ("E_svp", lambda: scf("def2-svp")),
                 ("E_d3", lambda: float(dftd3.DFTD3Dispersion(gto.M(atom=atoms, basis="sto-3g", charge=q, verbose=0),
                                    xc="b3lyp", version="d3bj").get_dispersion()["energy"]))]:
        if k not in d:
            d[k] = f(); json.dump(d, open(path(fr), "w"))
    d["dG_pcm"] = scf("def2-svp", EPS) - d["E_svp"]; json.dump(d, open(path(fr), "w"))


def G(fr):
    d = json.load(open(path(fr))) if os.path.exists(path(fr)) else {}
    return (d["E_gas"] + d["E_d3"] + d["dG_pcm"] + d["G_rrho"]) * H2KJ if "dG_pcm" in d else None


def report():
    a2, hs = G((ACID, ACID)), G((HSO4, ACID)); out = {}
    for n, (b, ps) in BASES.items():
        gb = G((b, ACID)); row = {}
        for p in ps:
            gp = G((p, ACID))
            if None not in (a2, hs, gb, gp):
                row[p] = {"dG": gp + hs - gb - a2,
                          "site_H_neutral": json.load(open(path((b, ACID))))["site_H"],
                          "site_H_prot": json.load(open(path((p, ACID))))["site_H"]}
        out[n] = row
        for p, v in row.items():
            print(f"{n:24s} {p:32s} dG {v['dG']:7.1f}  site-H neutral {v['site_H_neutral']:.2f} prot {v['site_H_prot']:.2f}")
    # Relative scheme (cancels HSO4- and ion-pair artefacts): L + refH+.H2SO4 -> LH+.H2SO4 + ref, ref = acetone,
    # dG(L) = dG_rel + 2.303RT(H0 - pK_ref) = dG_rel - 27.4.  Bare L in PCM; LH+ keeps one explicit H2SO4.
    rb, rp = BASES["cal acetone (-27)"][0], BASES["cal acetone (-27)"][1][0]
    g0, g1 = G((rb,)), G((rp, ACID)); off = 2.303 * R * T * (-12.0 + 7.2)
    print("relative scheme (ref acetone):")
    for n, (b, ps) in BASES.items():
        for p in ps:
            gb, gp = G((b,)), G((p, ACID))
            if None not in (g0, g1, gb, gp):
                v = gp + g0 - gb - g1 + off; out[n].setdefault(p, {})["dG_rel_acetone"] = v
                print(f"{n:24s} {p:32s} dG {v:7.1f}")
    json.dump(out, open(os.path.join(HERE, "protonation.json"), "w"), indent=1)


if __name__ == "__main__":
    if sys.argv[1:] == ["report"]:
        report(); sys.exit()
    nw = int(sys.argv[1]) if len(sys.argv) > 1 else os.cpu_count()
    cl = clusters(); ks = list(cl)
    with ProcessPoolExecutor(nw) as ex:
        for k, f in zip(ks, [ex.submit(xtb_task, k, cl[k]) for k in ks]):
            try: d = f.result(); print("xtb", ".".join(k), d["site_H"], d["imag"], flush=True)
            except Exception as e: print("xtb FAIL", k, e, flush=True)
    if "xtbonly" in sys.argv:
        sys.exit()
    ks = sorted([k for k in ks if os.path.exists(path(k))], key=lambda k: -len(json.load(open(path(k)))["xyz"]))
    with ProcessPoolExecutor(nw) as ex:
        for k, f in zip(ks, [ex.submit(dft_task, k, cl[k]) for k in ks]):
            try: f.result(); print("dft", ".".join(k), flush=True)
            except Exception as e: print("dft FAIL", k, e, flush=True)
    report()
