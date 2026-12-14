"""Relative cluster-continuum protonation in 100% H2SO4 (298 K, eps 100), n = 3 explicit H2SO4 everywhere:
   BH+(S)3 + Ref(S)3 -> B(S)3 + RefH+(S)3        (HSO4- never appears)
expected dG = 2.303RT(pK_B - pK_Ref).  Step 1 (this file): pairwise calibration on bases with literature pK_BH+.
Neutral clusters: H2SO4 placed away from the basic site; starts whose site gained a proton are rejected.
Cation clusters: one H2SO4 accepts the BH+ proton; starts that lost the proton are rejected.
Geometry GFN2-xTB/ALPB(water), 8 starts, lowest E kept -> ohess 298 K; energy B3LYP-D3BJ/def2-TZVP + PCM(SVP).
Usage: python prot2.py xtb|dft [workers] | report        Results: prot2/*.json, prot2_calib.json"""
import os, sys, json, re, subprocess, hashlib, shutil, itertools
import numpy as np
from concurrent.futures import ProcessPoolExecutor
import protonation as P

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "prot2"); WORK = os.path.join(HERE, "work", "prot2")
os.makedirs(OUT, exist_ok=True); os.makedirs(WORK, exist_ok=True)
ACID, N, T = P.ACID, 3, P.T
# name: (neutral, cation, pK_BH+ literature, source)   site = map 1
CAL = {
    "water":        ("[OH2:1]", "[OH3+:1]", -1.74, "convention, H3O+ (e.g. Perrin, Dissociation Constants)"),
    "acetone":      ("CC(=[O:1])C", "CC(=[OH+:1])C", -7.2, "Arnett, Prog. Phys. Org. Chem. 1963, 1, 223 (H0 method)"),
    "nitrobenzene": ("[O-][N+](=[O:1])c1ccccc1", "[O-][N+](=[OH+:1])c1ccccc1", -11.38, "Arnett 1963 / Gillespie (H0 method)"),
    "N-methylacetamide": ("CC(=[O:1])NC", "CC(=[OH+:1])NC", -0.42, "Cox & Yates compilation (amide O-protonation)"),
    "1,3-dimethylurea":  ("CNC(=[O:1])NC", "CNC(=[OH+:1])NC", 0.1, "urea pK_BH+ 0.1-0.2 (Cox & Yates); N,N'-dimethyl assumed same"),
}


def cid(k): return hashlib.md5((k + f"|n{N}").encode()).hexdigest()[:10]
def path(k): return os.path.join(OUT, cid(k) + ".json")


def nH_at(els, X, site):
    return sum(1 for i, e in enumerate(els) if e == "H" and np.linalg.norm(X[i] - X[site]) < 1.15)


def build(smi, cation, seed):
    rng = np.random.default_rng(seed)
    el, X, site = P.frag(smi, seed); X = X - X.mean(0)
    sd = X[site] / (np.linalg.norm(X[site]) + 1e-6)
    if np.linalg.norm(X[site]) < 0.3:
        sd = rng.normal(size=3); sd /= np.linalg.norm(sd)
    els, Xs, rmax = list(el), [X], np.linalg.norm(X, axis=1).max()
    for k in range(N):
        e2, Y, _ = P.frag(ACID, seed + k); Y = (P.rrot(rng) @ (Y - Y.mean(0)).T).T; r = np.linalg.norm(Y, axis=1).max()
        if cation and k == 0:          # acceptor of the BH+ proton
            u = sd + 0.4 * rng.normal(size=3); u /= np.linalg.norm(u); Y = Y + X[site] + u * (2.0 + r)
        else:                          # elsewhere; for neutral clusters keep away from the basic site
            while True:
                u = rng.normal(size=3); u /= np.linalg.norm(u)
                if cation or u @ sd < 0.0:
                    break
            Y = Y + u * (rmax + r + 1.8)
        els += e2; Xs.append(Y)
    X = np.vstack(Xs)
    return els, X, site


def xtb_task(key):
    name, cation = key.split("|"); cation = cation == "+"
    p = path(key)
    if os.path.exists(p):
        return json.load(open(p))
    smi = CAL[name][1 if cation else 0]; q = 1 if cation else 0
    wd = os.path.join(WORK, cid(key)); os.makedirs(wd, exist_ok=True)
    env = dict(os.environ, OMP_NUM_THREADS="1"); best = None; rej = 0
    for seed in range(8):
        els, X, site = build(smi, cation, 200 + 17 * seed)
        h0 = nH_at(els, X, site)          # protons on the site as built (neutral: B's own H; cation: incl. the extra H)
        open(f"{wd}/s{seed}.xyz", "w").write(f"{len(els)}\n\n" + "".join(f"{e} {a:.5f} {b:.5f} {c:.5f}\n" for e, (a, b, c) in zip(els, X)))
        r = subprocess.run([P.XTB, f"s{seed}.xyz", "--opt", "tight", "--alpb", "water", "--chrg", str(q),
                            "--namespace", f"s{seed}"], cwd=wd, capture_output=True, text=True, env=env)
        m = re.findall(r"TOTAL ENERGY\s+(-?\d+\.\d+)", r.stdout); f = f"{wd}/s{seed}.xtbopt.xyz"
        if not m or not os.path.exists(f):
            continue
        L = [l.split() for l in open(f).read().strip().splitlines()[2:]]
        Y = np.array([[float(v) for v in l[1:]] for l in L])
        if nH_at([l[0] for l in L], Y, site) != h0:   # proton moved onto (neutral) or off (cation) the site
            rej += 1; continue
        if best is None or float(m[-1]) < best[0]:
            best = (float(m[-1]), seed)
    if best is None:
        d = {"key": key, "rejected_all": True, "rejected": rej}
        json.dump(d, open(p, "w")); return d
    open(f"{wd}/thermo.inp", "w").write(f"$thermo\n   temp={T:.2f}\n$end\n")
    r = subprocess.run([P.XTB, f"s{best[1]}.xtbopt.xyz", "--ohess", "tight", "--alpb", "water", "--chrg", str(q),
                        "--input", "thermo.inp", "--namespace", "h"], cwd=wd, capture_output=True, text=True, env=env)
    G = [float(l.split()[4]) for l in r.stdout.splitlines() if re.match(r"\s*298\.15\s", l) and len(l.split()) >= 5]
    d = {"key": key, "charge": q, "xyz": open(f"{wd}/h.xtbopt.xyz").read(), "G_rrho": G[-1], "E_xtb": best[0],
         "rejected": rej, "imag": "significant imaginary" in r.stdout}
    json.dump(d, open(p, "w")); shutil.rmtree(wd, ignore_errors=True); return d


def dft_task(key):
    from pyscf import gto, dft, lib
    from pyscf.dispersion import dftd3
    lib.num_threads(1)
    p = path(key); d = json.load(open(p))
    if "dG_pcm" in d or "xyz" not in d:
        return key
    atoms, q = "\n".join(d["xyz"].strip().splitlines()[2:]), d["charge"]
    def scf(basis, eps=None):
        mol = gto.M(atom=atoms, basis=basis, charge=q, verbose=0)
        mf = dft.RKS(mol).density_fit(); mf.xc = "b3lyp"; mf.conv_tol = 1e-9
        mf.chkfile = os.path.join(WORK, f"{cid(key)}_{basis}_{eps or 0}.chk")   # saved every SCF cycle
        if os.path.exists(mf.chkfile):
            mf.init_guess = "chk"
        if eps:
            mf = mf.PCM(); mf.with_solvent.method = "IEF-PCM"; mf.with_solvent.eps = eps
        e = mf.kernel()
        if not mf.converged:
            mf = mf.newton(); e = mf.kernel()
        return float(e)
    if "E_d3" not in d:
        d["E_d3"] = float(dftd3.DFTD3Dispersion(gto.M(atom=atoms, basis="sto-3g", charge=q, verbose=0),
                                                xc="b3lyp", version="d3bj").get_dispersion()["energy"]); json.dump(d, open(p, "w"))
    for k, b in [("E_svp", "def2-svp"), ("E_gas", "def2-tzvp")]:
        if k not in d:
            d[k] = scf(b); json.dump(d, open(p, "w"))
    d["dG_pcm"] = scf("def2-svp", P.EPS) - d["E_svp"]; json.dump(d, open(p, "w"))
    return key


def G(key):
    d = json.load(open(path(key))) if os.path.exists(path(key)) else {}
    return (d["E_gas"] + d["E_d3"] + d["dG_pcm"] + d["G_rrho"]) * P.H2KJ if "dG_pcm" in d else None


def report():
    f = 2.303 * P.R * T; rows = []
    for a, b in itertools.combinations(CAL, 2):   # AH+ + B -> A + BH+
        g = [G(f"{a}|+"), G(f"{b}|0"), G(f"{a}|0"), G(f"{b}|+")]
        if None in g:
            continue
        calc = g[2] + g[3] - g[0] - g[1]; exp = f * (CAL[a][2] - CAL[b][2])
        rows.append({"A": a, "B": b, "calc": calc, "exp": exp, "err": calc - exp})
        print(f"{a:18s} -> {b:18s} calc {calc:7.1f}  exp {exp:7.1f}  err {calc-exp:6.1f}")
    rej = {k: json.load(open(path(k))).get("rejected") for k in KEYS if os.path.exists(path(k))}
    out = {"pairs": rows, "max_abs_err": max((abs(r["err"]) for r in rows), default=None), "rejected_starts": rej,
           "pK_lit": {k: [v[2], v[3]] for k, v in CAL.items()}}
    print("max |err|", out["max_abs_err"])
    json.dump(out, open(os.path.join(HERE, "prot2_calib.json"), "w"), indent=1)


KEYS = [f"{n}|{c}" for n in CAL for c in "0+"]
if __name__ == "__main__":
    mode = sys.argv[1]; nw = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    if mode == "report":
        report(); sys.exit()
    fn = xtb_task if mode == "xtb" else dft_task
    keys = KEYS if mode == "xtb" else sorted(KEYS, key=lambda k: len(CAL[k.split("|")[0]][0]))
    with ProcessPoolExecutor(nw) as ex:
        for k, fu in zip(keys, [ex.submit(fn, k) for k in keys]):
            try:
                r = fu.result(); print(mode, k, r.get("rejected") if isinstance(r, dict) else "ok",
                                       r.get("rejected_all", "") if isinstance(r, dict) else "", flush=True)
            except Exception as e:
                print(mode, "FAIL", k, e, flush=True)
    if mode == "dft":
        report()
