"""Barrier estimates for amine / phosphazene / phosphoramidate attack by S8, thiyl radicals and polysulfide anions.
Stages (idempotent; files in ts/<rxn>/):
  scan    GFN2/ALPB(CS2) relaxed scan of the driving distance (xtb $scan)           -> scan.json, scan_frames.xyz
  dftscan B3LYP-D3BJ/def2-SVP + PCM(eps 3.5, liquid S) single points on every frame   -> dftscan.json (DFT path maximum)
  tsopt   SVP+PCM TS search with geomeTRIC from the DFT path maximum; GFN2 Hessian as the start, 25-step rounds,
          stops if the driving distance slides > 0.45 A off the guess, geometry saved every step (ts_cur.xyz)                                      -> ts_svp.xyz
  sp      def2-TZVP+PCM on the TS (or the path max if tsopt failed) and on SVP-optimised separated reactants;
          G_RRHO from GFN2 (TS imag mode dropped); 1 M standard state               -> result.json
  table   ts/RESULTS.md
Usage: python ts.py STAGE RXN NTHREADS   |   python ts.py table
Caveats: B3LYP low on barriers by ~10-20 kJ/mol; PCM eps 3.5 is a proxy for the S8 melt; GFN2 thermo at DFT geometries."""
import os, sys, re, json, glob, subprocess
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); TSD = os.path.join(HERE, "ts")
XTB = "/tmp/claude-0/s/494505667444/scratchpad/tools/xtb-dist/bin/xtb"
HART = 2625.4996; RG = 8.314462618e-3; EPS = 3.5
RXNS = {   # value order: ionic amine route, phosphazene, phosphoramidate, PMe3 reference
 "B6_Me2NH_S8":                dict(smi="C[NH:1]C.[S:2]1SSSSSSS1", drive=(1, 2, 3.4, 1.70)),
 "B7_Me2NH_S8_2amine":         dict(smi="C[N:1]([H:3])C.[S:2]1SSSSSSS1.C[NH:4]C", drive=(1, 2, 3.4, 1.70), extra=[(3, 4, 1.95)]),
 "B1_phosphazeneN_S8":         dict(smi="CP(C)(C)=[N:1]C.[S:2]1SSSSSSS1", drive=(1, 2, 3.4, 1.70)),
 "B5_MeSSrad_phosphazeneN":    dict(smi="CP(C)(C)=[N:1]C.CS[S:2]", drive=(1, 2, 3.3, 1.75)),
 "B9_MeSSanion_phosphazeneP":  dict(smi="C[P:1](C)(C)=NC.CS[S-:2]", drive=(1, 2, 3.8, 2.15)),
 "B3_phosphoramidateN_S8":     dict(smi="COP(=O)(OC)[NH:1]C.[S:2]1SSSSSSS1", drive=(1, 2, 3.4, 1.70)),
 "B4_MeSSrad_abstracts_HN":    dict(smi="COP(=O)(OC)N([H:1])C.CS[S:2]", drive=(1, 2, 3.0, 1.35)),
 "B8_MeSSanion_phosphoramidateP": dict(smi="CO[P:1](=O)(OC)NC.CS[S-:2]", drive=(1, 2, 3.8, 2.20)),
 "B2_PMe3_S8_ref":             dict(smi="C[P:1](C)C.[S:2]1SSSSSSS1", drive=(1, 2, 3.6, 2.05)),
}
def safe(n): return re.sub(r"[^A-Za-z0-9_.=()-]", "_", n)
def rxyz(p):
    L = open(p).read().split("\n"); n = int(L[0])
    return [l.split()[0] for l in L[2:2 + n]], np.array([[float(v) for v in l.split()[1:4]] for l in L[2:2 + n]])
def wxyz(p, sy, X, c=""):
    open(p + ".tmp", "w").write(f"{len(sy)}\n{c}\n" + "".join(f"{s} {x:.6f} {y:.6f} {z:.6f}\n" for s, (x, y, z) in zip(sy, X)))
    os.replace(p + ".tmp", p)
def jdump(o, p): json.dump(o, open(p + ".tmp", "w"), indent=1); os.replace(p + ".tmp", p)
def sh(cmd, cwd):
    return subprocess.run("ulimit -s unlimited; " + cmd, shell=True, cwd=cwd,
                          env=dict(os.environ, OMP_NUM_THREADS=os.environ.get("OMP_NUM_THREADS", "1"), OMP_STACKSIZE="1G")).returncode
def molinfo(smi):
    from rdkit import Chem
    p = Chem.SmilesParserParams(); p.removeHs = False
    m = Chem.AddHs(Chem.MolFromSmiles(smi, p))
    return m, Chem.GetFormalCharge(m), sum(a.GetNumRadicalElectrons() for a in m.GetAtoms())
def embed(fm, seed):
    from rdkit.Chem import AllChem
    ps = AllChem.ETKDGv3(); ps.randomSeed = seed
    if AllChem.EmbedMolecule(fm, ps) != 0:
        ps.useRandomCoords = True
        if AllChem.EmbedMolecule(fm, ps) != 0: raise RuntimeError("embed failed")
    try:
        if AllChem.MMFFHasAllMoleculeParams(fm): AllChem.MMFFOptimizeMolecule(fm, maxIters=500)
        else: AllChem.UFFOptimizeMolecule(fm, maxIters=500)
    except Exception: pass
    return fm.GetConformer().GetPositions()
def skew(u): return np.array([[0, -u[2], u[1]], [u[2], 0, -u[0]], [-u[1], u[0], 0]])
def rot_to(a, b):
    v = np.cross(a, b); c = float(np.dot(a, b))
    if np.linalg.norm(v) < 1e-8:
        if c > 0: return np.eye(3)
        p = np.cross(a, [1, 0, 0]); p = p if np.linalg.norm(p) > 1e-3 else np.cross(a, [0, 1, 0]); p /= np.linalg.norm(p)
        return 2 * np.outer(p, p) - np.eye(3)
    K = skew(v); return np.eye(3) + K + K @ K / (1 + c)
def rot_axis(u, t): K = skew(u); return np.eye(3) + np.sin(t) * K + (1 - np.cos(t)) * K @ K
def unmapped(fm):
    from rdkit import Chem
    f = Chem.Mol(fm)
    for a in f.GetAtoms(): a.SetAtomMapNum(0)
    return Chem.MolToSmiles(Chem.RemoveHs(f))

def build(name, wd):
    from rdkit import Chem
    rx = RXNS[name]; m, chg, uhf = molinfo(rx["smi"])
    idx = {a.GetAtomMapNum(): a.GetIdx() for a in m.GetAtoms() if a.GetAtomMapNum()}
    mp = []; fms = Chem.GetMolFrags(m, asMols=True, fragsMolAtomMapping=mp)
    X = np.zeros((m.GetNumAtoms(), 3)); fragof = {}
    for k, (fm, mm) in enumerate(zip(fms, mp)):
        P = embed(fm, 11 + k)
        for j, i in enumerate(mm): X[i] = P[j]; fragof[i] = k
    i1, i2 = idx[rx["drive"][0]], idx[rx["drive"][1]]
    anchors = [(i1, i2, rx["drive"][2])] + [(idx[a], idx[b], d) for a, b, d in rx.get("extra", [])]
    placed = set(mp[fragof[i1]])
    for ia, ib, d in anchors:
        A = sorted(placed); B = list(mp[fragof[ib]]); ca = X[list(mp[fragof[ia]])].mean(0)
        u = X[ia] - ca; u = u / np.linalg.norm(u) if np.linalg.norm(u) > 0.3 else np.array([0, 0, 1.0])
        Y = X[B] - X[ib]; v = Y.mean(0); v = v / np.linalg.norm(v) if np.linalg.norm(v) > 0.3 else np.array([1.0, 0, 0])
        Y = Y @ rot_to(v, u).T; p = X[ia] + u * d; best = None
        for t in np.linspace(0, 2 * np.pi, 36, endpoint=False):
            Z = Y @ rot_axis(u, t).T + p; dm = np.linalg.norm(Z[:, None] - X[A][None], axis=2)
            dm[B.index(ib), A.index(ia)] = 99; s = dm.min()
            if best is None or s > best[0]: best = (s, Z)
        X[B] = best[1]; placed |= set(B)
    sy = [a.GetSymbol() for a in m.GetAtoms()]; wxyz(os.path.join(wd, "start.xyz"), sy, X, name)
    frags = []
    for fm in fms:
        u_ = unmapped(fm); _, c, s = molinfo(u_); frags.append(dict(smi=u_, chrg=c, uhf=s))
    jdump(dict(name=name, chrg=chg, uhf=uhf, i1=i1, i2=i2, drive=rx["drive"], frags=frags), os.path.join(wd, "info.json"))

def frames(p):
    L = open(p).read().split("\n"); out = []; i = 0
    while i < len(L) and L[i].strip():
        n = int(L[i]); e = re.search(r"energy:\s*(-?\d+\.\d+)", L[i + 1])
        out.append((float(e.group(1)) if e else None, [l.split()[0] for l in L[i + 2:i + 2 + n]],
                    np.array([[float(v) for v in l.split()[1:4]] for l in L[i + 2:i + 2 + n]]))); i += n + 2
    return out

def scan(name):
    wd = os.path.join(TSD, name); os.makedirs(wd, exist_ok=True)
    if os.path.exists(os.path.join(wd, "scan.json")): return
    build(name, wd); I = json.load(open(os.path.join(wd, "info.json")))
    d0, d1 = I["drive"][2], I["drive"][3]; n = int(round(abs(d0 - d1) / 0.1)) + 1
    open(os.path.join(wd, "scan.inp"), "w").write(
        f"$constrain\n force constant=1.0\n distance: {I['i1'] + 1}, {I['i2'] + 1}, {d0}\n$scan\n 1: {d0},{d1},{n}\n$end\n")
    sh(f"{XTB} start.xyz --gfn 2 --alpb cs2 --opt --input scan.inp --chrg {I['chrg']} --uhf {I['uhf']} > scan.out 2>&1", wd)
    F = frames(os.path.join(wd, "xtbscan.log"))
    if len(F) < n: raise RuntimeError(f"scan has {len(F)}/{n} frames")
    os.replace(os.path.join(wd, "xtbscan.log"), os.path.join(wd, "scan_frames.xyz"))
    E = np.array([f[0] for f in F]); d = [float(np.linalg.norm(f[2][I["i1"]] - f[2][I["i2"]])) for f in F]
    jdump(dict(r=d, dE_kJ=list((E - E[0]) * HART), imax=int(np.argmax(E))), os.path.join(wd, "scan.json"))

def mkmf(sy, X, chg, uhf, basis, log=None):
    from pyscf import gto, dft
    mol = gto.M(atom=[(s, tuple(x)) for s, x in zip(sy, X)], basis=basis, charge=chg, spin=uhf, unit="Angstrom",
                verbose=4 if log else 0, output=log, max_memory=9000)
    mf = (dft.UKS(mol) if uhf else dft.RKS(mol)).density_fit(); mf.xc = "b3lyp"; mf.disp = "d3bj"
    mf.conv_tol = 1e-8; mf.max_cycle = 150; mf = mf.PCM(); mf.with_solvent.eps = EPS
    return mf
def energy(sy, X, chg, uhf, basis, log=None):
    mf = mkmf(sy, X, chg, uhf, basis, log); e = mf.kernel()
    if not mf.converged:
        mf2 = mf.newton(); e = mf2.kernel(mf.make_rdm1())
        if not mf2.converged: raise RuntimeError("SCF not converged")
    return float(e)

def dftscan(name):
    wd = os.path.join(TSD, name); I = json.load(open(os.path.join(wd, "info.json"))); out = os.path.join(wd, "dftscan.json")
    R = json.load(open(out)) if os.path.exists(out) else dict(E=[])
    if R.get("done"): envelope(name); return
    F = frames(os.path.join(wd, "scan_frames.xyz"))
    for k in range(len(R["E"]), len(F)):          # checkpoint after every frame
        R["E"].append(energy(F[k][1], F[k][2], I["chrg"], I["uhf"], "def2-svp")); jdump(R, out)
    E = np.array(R["E"]); k = int(np.argmax(E)); R.update(dE_kJ=list((E - E[0]) * HART), imax=k, done=True,
        flag="no_barrier" if k == 0 else ("max_at_end" if k == len(E) - 1 else "ok"))
    wxyz(os.path.join(wd, "guess.xyz"), F[k][1], F[k][2], f"{name} DFT path max frame {k}"); jdump(R, out); envelope(name)

def envelope(name):
    """Extra GFN2 scans back outward from the product end and from the frame after every sudden drop (> 20 kJ/mol), DFT on
    their frames that beat the forward scan, then the lowest branch at each r. A one-way scan can hold a strained conformer
    until it snaps (B7: 75 kJ/mol drop when S8 flips); its maximum is then no saddle guess."""
    wd = os.path.join(TSD, name); I = json.load(open(os.path.join(wd, "info.json"))); out = os.path.join(wd, "dftscan.json")
    R = json.load(open(out))
    if R.get("env"): return R
    F = frames(os.path.join(wd, "scan_frames.xyz")); n = len(F); d0, d1 = I["drive"][2], I["drive"][3]
    st = sorted({n - 1} | {k + 1 for k in range(n - 2) if (F[k + 1][0] - F[k][0]) * HART < -20})
    st = [k for k in st if k > 0]; best = {k: ("f", F[k]) for k in range(n)}
    for k0 in st:
        bd = os.path.join(wd, f"back{k0}"); bf = os.path.join(bd, "frames.xyz"); os.makedirs(bd, exist_ok=True)
        if not os.path.exists(bf):
            r0 = d0 + (d1 - d0) * k0 / (n - 1); wxyz(os.path.join(bd, "start.xyz"), F[k0][1], F[k0][2], name)
            open(os.path.join(bd, "scan.inp"), "w").write(
                f"$constrain\n force constant=1.0\n distance: {I['i1'] + 1}, {I['i2'] + 1}, {r0:.4f}\n$scan\n 1: {r0:.4f},{d0},{k0 + 1}\n$end\n")
            sh(f"{XTB} start.xyz --gfn 2 --alpb cs2 --opt --input scan.inp --chrg {I['chrg']} --uhf {I['uhf']} > scan.out 2>&1", bd)
            if len(frames(os.path.join(bd, "xtbscan.log"))) < k0 + 1: raise RuntimeError(f"back scan from {k0} incomplete")
            os.replace(os.path.join(bd, "xtbscan.log"), bf)
        for k, f in enumerate(frames(bf)[::-1]):          # reversed: same driving distance as F[k]
            if (f[0] - best[k][1][0]) * HART < -2: best[k] = (f"b{k0}", f)
    EB = R.setdefault("E_back", {}); E = []; br = []
    for k in range(n):
        b, f = best[k]; e = R["E"][k]
        if b != "f":
            if str(k) not in EB: EB[str(k)] = energy(f[1], f[2], I["chrg"], I["uhf"], "def2-svp"); jdump(R, out)
            if EB[str(k)] < e: e = EB[str(k)]
            else: b, f = "f", F[k]
        E.append(e); br.append(b); best[k] = (b, f)
    E = np.array(E); k = int(np.argmax(E))
    R.update(env=list((E - E[0]) * HART), branch=br, imax=k, env_max=float((E[k] - E[:k + 1].min()) * HART),
             flag="no_barrier" if k == 0 else ("max_at_end" if k == n - 1 else "ok"))
    wxyz(os.path.join(wd, "guess.xyz"), best[k][1][1], best[k][1][2], f"{name} envelope max frame {k} {br[k]}"); jdump(R, out); return R

class Drift(Exception): pass

def xtb_hess(sy, X, chg, uhf, T, wd, tag, opt=False):
    d = os.path.join(wd, f"x_{tag}_{T}"); os.makedirs(d, exist_ok=True); wxyz(os.path.join(d, "in.xyz"), sy, X)
    open(os.path.join(d, "t.inp"), "w").write(f"$thermo\n temp={T}\n$end\n")
    sh(f"{XTB} in.xyz --gfn 2 --alpb cs2 {'--ohess vtight' if opt else '--hess'} --input t.inp --chrg {chg} --uhf {uhf} > xtb.out 2>&1", d)
    t = open(os.path.join(d, "xtb.out")).read()
    g = float(re.findall(r"G\(RRHO\) contrib\.\s+(-?\d+\.\d+)", t)[-1])
    return d, g

def tsopt(name):
    from pyscf.geomopt import geometric_solver
    wd = os.path.join(TSD, name); I = json.load(open(os.path.join(wd, "info.json"))); os.chdir(wd)
    if os.path.exists("ts_svp.xyz") or os.path.exists("tsopt_skip.json"): return
    R = envelope(name)
    if R["flag"] != "ok":
        jdump(dict(reason=R["flag"]), "tsopt_skip.json"); return
    i1, i2 = I["i1"], I["i2"]; dist = lambda X: float(np.linalg.norm(X[i1] - X[i2])); r0 = dist(rxyz("guess.xyz")[1])
    cur = "ts_cur.xyz" if os.path.exists("ts_cur.xyz") else "guess.xyz"
    for rnd in range(3):       # 25-step rounds: the BFGS Hessian needs room to improve on GFN2
        sy, X = rxyz(cur); d, _ = xtb_hess(sy, X, I["chrg"], I["uhf"], 400, wd, "tsh")
        h = np.array([float(v) for v in open(os.path.join(d, "hessian")).read().split()[1:]]); n3 = 3 * len(sy)
        mf = mkmf(sy, X, I["chrg"], I["uhf"], "def2-svp")
        def cb(env):
            Y = env["mol"].atom_coords(unit="Angstrom")
            if abs(dist(Y) - r0) > 0.45: raise Drift(f"driving distance {r0:.2f} -> {dist(Y):.2f} A")
            wxyz("ts_cur.xyz", sy, Y, "ts in progress")
        try: conv, m2 = geometric_solver.kernel(mf, transition=True, hess_data=h.reshape(n3, n3).tolist(), maxsteps=25, callback=cb, prefix="geo")
        except Drift as e:     # slid off the saddle: keep the path maximum instead
            jdump(dict(reason=f"slid off the saddle: {e}"), "tsopt_skip.json"); return
        X = m2.atom_coords(unit="Angstrom"); wxyz("ts_cur.xyz", sy, X, f"round {rnd}"); cur = "ts_cur.xyz"
        if conv:
            wxyz("ts_svp.xyz", sy, X, name); return
    jdump(dict(reason="not converged after 75 steps"), "tsopt_skip.json")

def fragref(f):
    fd = os.path.join(TSD, "frag", safe(f["smi"])); os.makedirs(fd, exist_ok=True); out = os.path.join(fd, "res.json")
    if os.path.exists(out): return json.load(open(out))
    from rdkit import Chem
    m = Chem.AddHs(Chem.MolFromSmiles(f["smi"])); X = embed(m, 5); sy = [a.GetSymbol() for a in m.GetAtoms()]
    d, g4 = xtb_hess(sy, X, f["chrg"], f["uhf"], 400, fd, "fr", opt=True); sy, X = rxyz(os.path.join(d, "xtbopt.xyz"))
    _, g5 = xtb_hess(sy, X, f["chrg"], f["uhf"], 500, fd, "fr")
    from pyscf.geomopt import geometric_solver
    here = os.getcwd(); os.chdir(fd)
    conv, m2 = geometric_solver.kernel(mkmf(sy, X, f["chrg"], f["uhf"], "def2-svp"), maxsteps=80, prefix="geo"); os.chdir(here)
    X = m2.atom_coords(unit="Angstrom"); wxyz(os.path.join(fd, "svp.xyz"), sy, X, f["smi"])
    r = dict(smi=f["smi"], E_tz=energy(sy, X, f["chrg"], f["uhf"], "def2-tzvp"), G400=g4, G500=g5, svp_conv=bool(conv))
    jdump(r, out); return r

def sp(name):
    wd = os.path.join(TSD, name); I = json.load(open(os.path.join(wd, "info.json")))
    D = envelope(name); kind = "ts_svp" if os.path.exists(os.path.join(wd, "ts_svp.xyz")) else "path_max"
    sy, X = rxyz(os.path.join(wd, "ts_svp.xyz" if kind == "ts_svp" else "guess.xyz"))
    c = os.path.join(wd, f"sp_{kind}.json")
    if not os.path.exists(c):
        jdump(dict(E_tz=energy(sy, X, I["chrg"], I["uhf"], "def2-tzvp", log=os.path.join(wd, "sp_tz.log"))), c)
    Ets = json.load(open(c))["E_tz"]; G = {T: xtb_hess(sy, X, I["chrg"], I["uhf"], T, wd, "ts")[1] for T in (400, 500)}
    FR = [fragref(f) for f in I["frags"]]; nf = len(FR); dE = (Ets - sum(f["E_tz"] for f in FR)) * HART
    res = dict(name=name, ts_kind=kind, flag=D["flag"], dE_tz_kJ=dE,
               dE_svp_path_kJ=D["env_max"],
               dE_gfn2_path_kJ=max(json.load(open(os.path.join(wd, "scan.json")))["dE_kJ"]))
    for T in (400, 500):
        res[f"dG{T}_kJ"] = dE + (G[T] - sum(f[f"G{T}"] for f in FR)) * HART + (1 - nf) * RG * T * np.log(0.0820574 * T)
    jdump(res, os.path.join(wd, "result.json"))

def table():
    L = ["# S8 / thiyl / polysulfide barriers (B3LYP-D3BJ/def2-TZVP+PCM(3.5)//SVP+PCM, GFN2 RRHO, 1 M), kJ/mol", "",
         "Compare with the copy-cycle window: unwanted chemistry needs dG# >= G_dec (202 at 400 K, 253 at 500 K).", "",
         "| reaction | TS geometry | flag | dE# TZ | dG# 400 K | dG# 500 K | SVP path max | GFN2 path max |", "|---|---|---|---|---|---|---|---|"]
    for n in RXNS:
        p = os.path.join(TSD, n, "result.json")
        if os.path.exists(p):
            r = json.load(open(p))
            L.append(f"| {n} | {r['ts_kind']} | {r['flag']} | {r['dE_tz_kJ']:.1f} | {r['dG400_kJ']:.1f} | {r['dG500_kJ']:.1f} | "
                     f"{r['dE_svp_path_kJ']:.1f} | {r['dE_gfn2_path_kJ']:.1f} |")
        else: L.append(f"| {n} | not done | | | | | | |")
    L += ["", "path_max = TZ energy at the DFT maximum of the lower envelope of the forward and backward GFN2 scans (upper-bound-like estimate, TS search failed or skipped).",
          "max_at_end: energy still rising at the end of the scan (the product is uphill; dE# is a lower bound).",
          "Pseudo-first-order in neat S8 (~7 M): subtract RT ln 7 (6.5 kJ/mol at 400 K) for the S8 reactions."]
    open(os.path.join(TSD, "RESULTS.md"), "w").write("\n".join(L) + "\n")

if __name__ == "__main__":
    st = sys.argv[1]
    if st == "table": table()
    else: dict(scan=scan, dftscan=dftscan, tsopt=tsopt, sp=sp)[st](sys.argv[2])
