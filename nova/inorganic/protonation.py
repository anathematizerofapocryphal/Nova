"""Cluster-continuum proton transfer in liquid NH3 (10 Dec ~02:00 UTC).
Bare PCM gave MeS- + NH4+ -> MeSH + NH3 at -76 and acetate + NH4+ -> AcOH + NH3 at -48 kJ/mol. The second
contradicts experiment: acetic acid is a strong (levelled) acid in liquid NH3, i.e. that reaction is uphill.
Continuum models fail for small ions whose solvation is mostly specific H-bonds, so here each ion and its
partner carry explicit NH3 molecules:
     A-(NH3)3 + NH4+(NH3)4  ->  HA(NH3)3 + (NH3)5          (atoms and NH3 counts balance; 2 -> 2 species)
Same method as readout.py: GFN2 geometry + RRHO (240 K, ALPB), M06-2X/def2-TZVP + IEF-PCM(eps of NH3) from SVP.
Three starts per cluster (random NH3 spins), lowest GFN2 free energy goes to DFT.  Calibration: the acetate
reaction must come out uphill.  Usage: python protonation.py [species ...]   (results in protonation/)"""
import os, sys, json, re, time
import numpy as np
import readout as R

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "protonation")
os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(11)


def nh3(Npos, hdir=None, lpdir=None):
    """NH3 at Npos. hdir: one N-H points this way (H-bond donor). lpdir: lone pair points this way (acceptor)."""
    s, X, lp, d, q = R.frag("NH3")
    if lpdir is not None:
        Rm = R.rot_to(lp, lpdir / np.linalg.norm(lpdir))
    else:
        h = X[1] / np.linalg.norm(X[1]); Rm = R.rot_to(h, hdir / np.linalg.norm(hdir))
    ax = (lpdir if lpdir is not None else hdir); ax = ax / np.linalg.norm(ax)
    th = rng.uniform(0, 2 * np.pi)                     # random spin about the bond axis
    K = np.array([[0, -ax[2], ax[1]], [ax[2], 0, -ax[0]], [-ax[1], ax[0], 0]])
    Rs = np.eye(3) + np.sin(th) * K + (1 - np.cos(th)) * K @ K
    Y = (Rs @ (Rm @ X.T)).T + Npos
    return s, list(Y)


def cone(axis, n, ang=55.0):
    a = axis / np.linalg.norm(axis); p = np.cross(a, [1, 0, 0] if abs(a[0]) < 0.9 else [0, 1, 0]); p /= np.linalg.norm(p)
    q = np.cross(a, p); t = np.radians(ang)
    return [np.cos(t) * a + np.sin(t) * (np.cos(2 * np.pi * k / n) * p + np.sin(2 * np.pi * k / n) * q) for k in range(n)]


def build(name):
    if name == "NH4+(NH3)4":
        s, X, lp, d, q = R.frag("NH4+"); S, Y = list(s), list(X)
        for i in range(1, 5):
            v = X[i] - X[0]; v /= np.linalg.norm(v)
            a, b = nh3(X[0] + 2.85 * v, lpdir=-v); S += a; Y += b
        return S, np.array(Y), 1
    if name == "(NH3)5":
        s, X, lp, d, q = R.frag("NH3"); S, Y = list(s), list(X)
        for i in range(1, 4):
            v = X[i] - X[0]; v /= np.linalg.norm(v)
            a, b = nh3(X[0] + 3.3 * v, lpdir=-v); S += a; Y += b
        a, b = nh3(X[0] + 3.3 * lp, hdir=-lp); S += a; Y += b
        return S, np.array(Y), 0
    lig = name.split("(")[0]
    s, X, lp, d, q = R.frag(lig); S, Y = list(s), list(X)
    r = 3.35 if s[d] == "S" else 2.9
    dirs = cone(lp, 3)
    if q == 0:                                          # neutral acid: one NH3 accepts the acid H, two solvate the donor
        hs = [i for i, a in enumerate(s) if a == "H" and s[int(np.argmin([np.linalg.norm(X[i] - X[j]) if j != i else 9
                                                                           for j in range(len(s))]))] in ("S", "O")]
        h = hs[0]; heavy = int(np.argmin([np.linalg.norm(X[h] - X[j]) if s[j] != "H" else 9 for j in range(len(s))]))
        v = X[h] - X[heavy]; v /= np.linalg.norm(v)
        a, b = nh3(X[h] + 1.95 * v, lpdir=-v); S += a; Y += b
        dirs = dirs[:2]
    for v in dirs:
        a, b = nh3(X[d] + r * v, hdir=-v); S += a; Y += b
    return S, np.array(Y), q


def run(name):
    fn = os.path.join(OUT, re.sub(r"[()+]", "_", name) + ".json")
    if os.path.exists(fn): return json.load(open(fn))
    t0 = time.time(); best = None
    for k in range(3):
        wd = os.path.join(OUT, "w_" + re.sub(r"[()+]", "_", name) + f"_{k}"); os.makedirs(wd, exist_ok=True)
        S, X, q = build(name); R.wxyz(os.path.join(wd, "s.xyz"), S, X)
        extra = f"--chrg {q} --alpb acetonitrile"
        open(os.path.join(wd, "o.inp"), "w").write("$opt\n engine=lbfgs\n maxcycle=1000\n$end\n")
        R.xtb(f"s.xyz --opt tight --input o.inp {extra} --namespace o", wd)
        if not os.path.exists(os.path.join(wd, "o.xtbopt.xyz")): continue
        S2, X2 = R.rxyz(os.path.join(wd, "o.xtbopt.xyz"))
        open(os.path.join(wd, "t.inp"), "w").write(f"$thermo\n temp={R.T:.2f}\n$end\n")
        out = R.xtb(f"o.xtbopt.xyz --hess --input t.inp {extra} --namespace h", wd)
        G = None; E = None
        for line in out.splitlines():
            p = line.split()
            if len(p) >= 5 and p[0] == f"{R.T:.2f}": G = float(p[4])
            if "TOTAL ENERGY" in line: E = float(p[3])
        m = re.search(r"# imaginary freq\.\s+(\d+)", out); nimag = int(m.group(1)) if m else 0
        if G is None or E is None: continue
        if best is None or E + G < best[0]: best = (E + G, S2, X2, G, nimag, k)
    _, S, X, G, nimag, k = best
    # did a proton move?  report N-H count of the NH3/NH4 units and acid H
    e = R.dft(S, X, q, 0)
    Gtot = (e["E_tz"] + e["dG_pcm"] + G) * R.HART
    d = dict(name=name, charge=q, G_rrho=G, nimag=nimag, start=k, **e, G=Gtot, sec=time.time() - t0, syms=S, X=X.tolist())
    json.dump(d, open(fn, "w"), indent=1)
    print(f"{name}: done {time.time()-t0:.0f}s conv={e['conv']} nimag={nimag}", flush=True)
    return d


if __name__ == "__main__":
    sp = sys.argv[1:] or ["NH4+(NH3)4", "(NH3)5", "acetate(NH3)3", "AcOH(NH3)3", "MeS-(NH3)3", "MeSH(NH3)3"]
    for s in sp:
        try: run(s)
        except Exception as ex: print(f"{s}: FAILED {ex!r}", flush=True)
    G = {}
    for s in ["NH4+(NH3)4", "(NH3)5", "acetate(NH3)3", "AcOH(NH3)3", "MeS-(NH3)3", "MeSH(NH3)3"]:
        fn = os.path.join(OUT, re.sub(r"[()+]", "_", s) + ".json")
        if os.path.exists(fn): G[s] = json.load(open(fn))["G"]
    for a, ha in (("acetate", "AcOH"), ("MeS-", "MeSH")):
        k = [f"{a}(NH3)3", "NH4+(NH3)4", f"{ha}(NH3)3", "(NH3)5"]
        if all(x in G for x in k):
            print(f"{a} + NH4+ -> {ha} + NH3 (cluster-continuum, 240 K): dG = {G[k[2]] + G[k[3]] - G[k[0]] - G[k[1]]:.1f} kJ/mol")
    print("ALLDONE", flush=True)
