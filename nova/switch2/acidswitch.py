"""WS4 task 1: acid switch in acid side-phases (liquid H2S 200 K, HF 273 K, conc. H2SO4 298 K), cluster-continuum.
Method = inorganic/protonation.py generalised: each solute carries 3 explicit solvent molecules, the lyonium ion
(H3S+, H2F+, H3SO4+) carries 3; GFN2 geometry (ALPB proxy) + RRHO at the phase T, best of 3 random starts,
M06-2X/def2-TZVP + IEF-PCM(eps of phase, SVP) via readout.dft.  Metal complexes have solvent molecules as the
other ligands (Cu(I) CN 2, Mg(II) CN 6), no outer shell (as readout.py).  All reactions are 2 -> 2 species:
  free letter:  L(S)3 + LyH+(S)3 -> HL(S)3 + (S)4
  release:      [M L (S)(cn-1)] + LyH+(S)3 -> [M (S)cn] + HL(S)3
Usage: python acidswitch.py WORKER NWORKERS | report"""
import os, sys, json, re, time, shutil
import numpy as np
sys.path.insert(0, "/home/user/nova/inorganic")
import readout as R
import ckpt

HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "proton"); os.makedirs(OUT, exist_ok=True)
# phase: (solvent, lyonium, T, eps, ALPB proxy for geometry)
PH = {"HF": ("HF", "H2F+", 273.15, 84.0, "water"), "H2S": ("H2S", "H3S+", 200.0, 9.3, "ch2cl2"),
      "H2SO4": ("H2SO4", "H3SO4+", 298.15, 100.0, "water")}
R.LIGANDS.update({"H2S": ("S", 0, 0), "HF": ("F", 0, 0), "H2SO4": ("OS(=O)(=O)O", 2, 0), "H3S+": ("[SH3+]", 0, 1),
                  "H2F+": ("[FH2+]", 0, 1), "H3SO4+": ("OS(=O)(O)=[OH+]", 2, 1), "imidH+": ("c1c[nH]c[nH+]1", 4, 1)})
PH["NH3"] = ("NH3", "NH4+", 240.0, 22.4, "acetonitrile")      # review fix 1: leaving-group deprotonation in NH3
R.LIGANDS.update({"F-": ("[F-]", 0, -1), "MePO2OH": ("COP(C)(=O)O", 5, 0), "MePO2O-": ("COP(C)(=O)[O-]", 5, -1),
                  "MeSO2H": ("CS(=O)O", 3, 0), "MeSO2-": ("CS(=O)[O-]", 3, -1), "pyS=": ("S=c1cccc[nH]1", 0, 0),
                  "pyS-": ("[S-]c1ccccn1", 0, -1), "MeSSH": ("CSS", 2, 0), "MeSS-": ("CS[S-]", 2, -1),
                  "PhNO2": ("[O-][N+](=O)c1ccccc1", 0, 0), "PhNO2H+": ("O[N+](=O)c1ccccc1", 0, 1),
                  "DNA": ("Nc1ccc(cc1[N+](=O)[O-])[N+](=O)[O-]", 0, 0), "DNAH+": ("[NH3+]c1ccc(cc1[N+](=O)[O-])[N+](=O)[O-]", 0, 1),
                  "AcOH2+": ("CC(O)=[OH+]", 3, 1), "py": ("c1ccncc1", 3, 0), "pyH+": ("c1cc[nH+]cc1", 3, 1),
                  "PhNH2": ("Nc1ccccc1", 0, 0), "PhNH3+": ("[NH3+]c1ccccc1", 0, 1)})
NH3DEP = [("acetate", "AcOH"), ("F-", "HF"), ("MePO2O-", "MePO2OH"), ("MeSO2-", "MeSO2H"), ("pyS-", "pyS="), ("MeSS-", "MeSSH")]
# review fix 2: calibration bases, aqueous-scale pKBH+ (Hammett framework), and neat-medium H0
CAL = {"H2SO4": [("PhNO2", "PhNO2H+", -11.38), ("DNA", "DNAH+", -4.53), ("AcOH", "AcOH2+", -6.1), ("imidazole", "imidH+", 6.95)],
       "HF": [("PhNO2", "PhNO2H+", -11.38), ("DNA", "DNAH+", -4.53), ("AcOH", "AcOH2+", -6.1), ("imidazole", "imidH+", 6.95)],
       "H2S": [("py", "pyH+", 5.23), ("PhNH2", "PhNH3+", 4.60), ("imidazole", "imidH+", 6.95)]}
RELREF = {"HF": ["DNA", "PhNO2"], "H2SO4": ["DNA", "PhNO2"]}
H0 = {"H2SO4": -11.9, "HF": -15.1, "H2S": None}
PAIRS = [("acetate", "AcOH"), ("MeS-", "MeSH"), ("HS-", "H2S"), ("imidazole", "imidH+")]
BOUND = [("Cu", "MeS-"), ("Cu", "HS-"), ("Cu", "imidazole"), ("Mg", "acetate"), ("Mg", "imidazole")]
MET = {"Cu": (1, 2, 1.95), "Mg": (2, 6, 2.10)}
HET = ("N", "O", "S", "F")
rng = np.random.default_rng(4)


def rot(a, b): return R.rot_to(a / np.linalg.norm(a), b / np.linalg.norm(b))


def spin(ax, th):
    ax = ax / np.linalg.norm(ax); K = np.array([[0, -ax[2], ax[1]], [ax[2], 0, -ax[0]], [-ax[1], ax[0], 0]])
    return np.eye(3) + np.sin(th) * K + (1 - np.cos(th)) * K @ K


def bonded_H(s, X, i):
    cut = 1.5 if s[i] == "S" else 1.2
    return [j for j in range(len(s)) if s[j] == "H" and np.linalg.norm(X[j] - X[i]) < cut]


def place(S, Y, solv, site, v, role):
    """add one solvent molecule. role 'acc': solvent heteroatom accepts from H at site; 'don': solvent H donates."""
    s, F, lp, d, q = R.frag(solv)
    for it in range(80):
        vv = v + 0.25 * rng.normal(size=3); vv /= np.linalg.norm(vv)
        if role == "acc":
            G = (rot(lp, -vv) @ F.T).T; anchor = d; r = 1.9 if s[d] != "S" else 2.3
        else:
            hs = [j for j in range(len(s)) if s[j] == "H"]; h = hs[rng.integers(len(hs))]
            hv = F[h] - F[d]; G = (rot(hv, -vv) @ F.T).T; anchor = h; r = 1.9 if S[site] != "S" else 2.4
        G = (spin(vv, rng.uniform(0, 2 * np.pi)) @ G.T).T
        G = G - G[anchor] + Y[site] + (r + 0.02 * it) * vv
        if min(np.linalg.norm(np.array(Y)[:, None] - G[None], axis=2).ravel()) > 1.45:
            return S + s, Y + list(G)
    return S + s, Y + list(G)


def solvated(solute, solv, n=3):
    s, X, lp, d, q = R.frag(solute); S, Y = list(s), list(X)
    acid = [(j, i) for i in range(len(s)) if s[i] in HET for j in bonded_H(s, X, i)]
    sites = [("acc", j, X[j] - X[i]) for j, i in acid]
    acc = [("don", i, lp if i == d else -sum((X[k] - X[i]) / np.linalg.norm(X[k] - X[i]) for k in range(len(s))
            if k != i and np.linalg.norm(X[k] - X[i]) < 1.9)) for i in range(len(s)) if s[i] in HET]
    acc.sort(key=lambda t: t[1] != d)
    sites = sites + acc if q > 0 else acc[:1] + sites + acc[1:]
    for k in range(n):
        role, i, v = sites[k % len(sites)]
        if k >= len(sites): v = v + rng.normal(size=3)
        S, Y = place(S, Y, solv, i, np.asarray(v, float) / np.linalg.norm(v), role)
    return S, np.array(Y), q, 0


def complex_(M, lig, solv):
    z, cn, r = MET[M]; S, Y, q = [M], [np.zeros(3)], z
    for k, dv in enumerate(R.dirs(cn)):
        name = lig if (k == 0 and lig != solv) else solv
        s, F, lp, d, ql = R.frag(name)
        F = (rot(lp, -dv) @ F.T).T
        F = (spin(dv, rng.uniform(0, 2 * np.pi)) @ F.T).T + dv * (r + (0.3 if s[d] == "S" else 0.0))
        S += s; Y += list(F); q += ql
    return S, np.array(Y), q, 0


def species_list():
    L = []
    for ph, (solv, ly, T, eps, alpb) in PH.items():
        if ph == "NH3": continue
        L += [(ph, solv), (ph, ly)] + [(ph, x) for p in PAIRS for x in p] + [(ph, f"C:{M}:{solv}") for M in MET]
        L += [(ph, f"C:{M}:{l}") for M, l in BOUND]
    L += [("NH3", x) for x in ("NH3", "NH4+")] + [("NH3", x) for p in NH3DEP for x in p]
    L += [(ph, x) for ph, c in CAL.items() for b, bh, _ in c for x in (b, bh)]
    seen, out = set(), []
    for x in L:
        if x not in seen: seen.add(x); out.append(x)
    return out


def fname(ph, name): return os.path.join(OUT, f"{ph}_{re.sub(r'[^A-Za-z0-9]', '_', name)}.json")


def nH(S, X):
    return sum(len(bonded_H(S, X, i)) for i in range(len(S)) if S[i] in HET)


def prep(ph, name):
    """xTB part (any core): best of 3 starts, saved to <name>.prep.json; work dirs removed."""
    fn = fname(ph, name); pf = fn[:-5] + ".prep.json"
    if os.path.exists(pf): return json.load(open(pf))
    solv, ly, T, eps, alpb = PH[ph]; t0 = time.time(); best = None
    for k in range(3):                          # checkpointed: per-start result (res.json), opt resumes from last frame
        wd = fn[:-5] + f"_w{k}"; os.makedirs(wd, exist_ok=True); rf = os.path.join(wd, "res.json")
        if name.startswith("C:"): q, upe = complex_(*name.split(":")[1:], solv)[2:]
        else: q, upe = solvated(name, solv)[2:]
        if os.path.exists(rf):
            r = json.load(open(rf))
            if r and (best is None or r["E"] + r["G"] < best[0]):
                best = (r["E"] + r["G"], r["S"], np.array(r["X"]), r["G"], r["nimag"], k, r["h0"], r["h1"])
            continue
        s0 = os.path.join(wd, "s0.xyz")
        if os.path.exists(s0): S, X = R.rxyz(s0)
        else:
            if name.startswith("C:"):
                _, M, l = name.split(":"); S, X, q, upe = complex_(M, l, solv)
            else:
                S, X, q, upe = solvated(name, solv)
            R.wxyz(s0, S, X)
        lg = os.path.join(wd, "o.xtbopt.log"); Xs = X
        if os.path.exists(lg) and not os.path.exists(os.path.join(wd, "o.xtbopt.xyz")):
            L = open(lg).read().split("\n"); n = len(S); fr = [i for i in range(0, len(L) - n - 1, n + 2) if L[i].strip() == str(n)]
            if fr: Xs = np.array([[float(v) for v in l.split()[1:4]] for l in L[fr[-1] + 2: fr[-1] + 2 + n]])
        R.wxyz(os.path.join(wd, "s.xyz"), S, Xs)
        ex = f"--chrg {q} --uhf {upe} --alpb {alpb}"
        open(os.path.join(wd, "o.inp"), "w").write("$opt\n engine=lbfgs\n maxcycle=1500\n$end\n")
        if not os.path.exists(os.path.join(wd, "o.xtbopt.xyz")):
            if os.path.exists(lg): os.replace(lg, lg + ".old")
            R.xtb(f"s.xyz --opt tight --input o.inp {ex} --namespace o", wd)
        if not os.path.exists(os.path.join(wd, "o.xtbopt.xyz")): json.dump({}, open(rf, "w")); continue
        S2, X2 = R.rxyz(os.path.join(wd, "o.xtbopt.xyz"))
        open(os.path.join(wd, "t.inp"), "w").write(f"$thermo\n temp={T:.2f}\n$end\n")
        out = R.xtb(f"o.xtbopt.xyz --hess --input t.inp {ex} --namespace h", wd)
        G = E = None
        for line in out.splitlines():
            p = line.split()
            if len(p) >= 5 and p[0] == f"{T:.2f}": G = float(p[4])
            if "TOTAL ENERGY" in line: E = float(p[3])
        m = re.search(r"# imaginary freq\.\s+(\d+)", out); nimag = int(m.group(1)) if m else 0
        if G is None or E is None: json.dump({}, open(rf, "w")); continue
        json.dump(dict(E=E, G=G, S=S2, X=X2.tolist(), nimag=nimag, h0=nH(S, X), h1=nH(S2, X2)), open(rf, "w"))
        if best is None or E + G < best[0]: best = (E + G, S2, X2, G, nimag, k, nH(S, X), nH(S2, X2))
    _, S, X, G, nimag, k, h0, h1 = best
    for k2 in range(3): shutil.rmtree(fn[:-5] + f"_w{k2}", ignore_errors=True)
    d = dict(S=S, X=X.tolist(), q=q, upe=upe, G=G, nimag=nimag, k=k, h0=h0, h1=h1, sec=time.time() - t0)
    json.dump(d, open(pf, "w")); return d


def run(ph, name):
    fn = fname(ph, name)
    if os.path.exists(fn): return
    pf = fn[:-5] + ".prep.json"; t0 = time.time()
    while os.path.isdir(fn[:-5] + ".pclaim") and not os.path.exists(pf): time.sleep(30)
    p = prep(ph, name); solv, ly, T, eps, alpb = PH[ph]
    S, X, q, upe, G, nimag, k, h0, h1 = p["S"], np.array(p["X"]), p["q"], p["upe"], p["G"], p["nimag"], p["k"], p["h0"], p["h1"]
    R.EPS = eps
    tag = os.path.basename(fn)[:-5]; e = ckpt.dft(S, X, q, upe, eps=eps, tag=tag)
    d = dict(phase=ph, name=name, T=T, eps=eps, charge=q, G_rrho=G, nimag=nimag, start=k, nH_start=h0, nH_opt=h1,
             **e, G=(e["E_tz"] + e["dG_pcm"] + G) * R.HART, sec=time.time() - t0, syms=S, X=X.tolist())
    if name.startswith("C:"):
        d["M_contacts"] = sorted(float(x) for x in np.linalg.norm(X[1:] - X[0], axis=1) if x < 3.0)
    json.dump(d, open(fn, "w"), indent=1); ckpt.clean(tag)
    print(f"{ph} {name}: {time.time()-t0:.0f}s conv={e['conv']} nimag={nimag}", flush=True)


def moved(ph, n):
    """True if the solute picked up/lost a proton during the GFN2 optimisation (levelling inside the cluster)."""
    fn = fname(ph, n)
    if n.startswith("C:") or not os.path.exists(fn): return None
    d = json.load(open(fn)); s0 = R.frag(n)[0]; S, X = d["syms"], np.array(d["X"]); heavy = [i for i in range(len(s0)) if S[i] != "H"]
    h = sum(1 for j, a in enumerate(S) if a == "H" and min(np.linalg.norm(X[j] - X[i]) for i in heavy) < (1.45 if any(S[i] == "S" for i in heavy) else 1.2))
    return h != sum(1 for a in s0 if a == "H")


def report():
    mv = {f"{ph}:{n}": moved(ph, n) for ph, n in species_list()}
    def g(ph, n):
        fn = fname(ph, n); return json.load(open(fn))["G"] if os.path.exists(fn) else None
    res = {}
    ln10 = 8.314462618e-3 * np.log(10)
    for ph, (solv, ly, *_) in PH.items():
        if ph == "NH3":
            for L, HL in NH3DEP:
                v = [g(ph, x) for x in (HL, solv, L, ly)]
                res[f"NH3 deprot {HL}->{L}"] = None if None in v else v[2] + v[3] - v[0] - v[1]
            continue
        T = PH[ph][2]; cal = []
        for B, BH, pk in CAL[ph]:
            v = [g(ph, x) for x in (B, ly, BH, solv)]
            if None not in v: cal.append((B, pk, v[2] + v[3] - v[0] - v[1]))
        # relative scheme: dG_calc(B) = -RT ln10 pK + c ; c from the calibration bases, residuals = method error
        c = float(np.mean([d + ln10 * T * pk for _, pk, d in cal])) if cal else None
        for B, pk, d in cal: res[f"{ph} cal {B} (pK {pk}) resid"] = d + ln10 * T * pk - c
        res[f"{ph} cal offset c"] = c
        ref = None
        if ph == "H2S":     # review 15 Dec: aqueous pKa does not transfer to eps 9 / 200 K -> relative scheme only, no pK/H0
            ref = next((d for B, pk, d in cal if B == "imidazole"), None); c = None
        def pK(d): return None if (d is None or c is None) else (c - d) / (ln10 * T)
        for L, HL in PAIRS:
            v = [g(ph, x) for x in (L, ly, HL, solv)]
            res[f"{ph} free {L}->{HL}"] = d = None if None in v else v[2] + v[3] - v[0] - v[1]
            res[f"{ph} pK {L}"] = pK(d)
            if ref is not None and d is not None: res[f"{ph} rel {L} + imidH+ -> {HL} + imidazole"] = d - ref
        for M, L in BOUND:
            HL = dict(PAIRS)[L]
            v = [g(ph, f"C:{M}:{L}"), g(ph, ly), g(ph, f"C:{M}:{solv}"), g(ph, HL)]
            res[f"{ph} release {M}-{L}"] = d = None if None in v else v[2] + v[3] - v[0] - v[1]
            res[f"{ph} pK release {M}-{L}"] = p = pK(d)
            if ref is not None and d is not None: res[f"{ph} rel release {M}-{L} by imidH+"] = d - ref
            if p is not None and H0[ph] is not None: res[f"{ph} dG release at neat H0 {M}-{L}"] = -ln10 * T * (p - H0[ph])
        # relative scheme (calibration failed, residuals 20-125 kJ/mol, not constant): proton donor = an intact weak
        # reference base BH+ with known pK; the neat medium's real acidity (H0, i.e. its real lyonium activity, not 1 M)
        # enters as dG = dG_rel - RT ln10 (pK_ref - H0)
        for R in RELREF.get(ph, []):
            dR = next((d for B_, pk, d in cal if B_ == R), None); pkR = dict((b, pk) for b, _, pk in CAL[ph])[R]
            if dR is None or mv.get(f"{ph}:{R}") or mv.get(f"{ph}:{dict((b, bh) for b, bh, _ in CAL[ph])[R]}"): continue
            for M, L in BOUND:
                d = res.get(f"{ph} release {M}-{L}")
                if d is None: continue
                res[f"{ph} relH0 release {M}-{L} via {R}"] = d - dR - ln10 * T * (pkR - H0[ph])
    for k, v in res.items(): print(f"{k:40s} {'pending' if v is None else f'{v:8.1f}'}")
    print("proton moved in cluster:", " ".join(k for k, v in mv.items() if v))
    res["proton_moved_in_cluster"] = sorted(k for k, v in mv.items() if v)
    json.dump(res, open(os.path.join(HERE, "acidswitch.json"), "w"), indent=1)


if __name__ == "__main__":
    if sys.argv[1] == "report": report(); sys.exit()
    if sys.argv[1] == "xtb":                     # xTB-only worker: pre-optimise everything ahead of the DFT workers
        for ph, n in species_list():
            if os.path.exists(fname(ph, n)) or os.path.exists(fname(ph, n)[:-5] + ".prep.json"): continue
            try: os.mkdir(fname(ph, n)[:-5] + ".pclaim")
            except FileExistsError: continue
            try: prep(ph, n); print(f"prep {ph} {n}", flush=True)
            except Exception as ex: print(f"prep {ph} {n}: FAILED {ex!r}", flush=True); os.rmdir(fname(ph, n)[:-5] + ".pclaim")
        sys.exit()
    w, nw = int(sys.argv[1]), int(sys.argv[2])
    for ph, n in species_list():
        c = fname(ph, n)[:-5] + ".claim"
        if os.path.exists(fname(ph, n)): continue
        try: os.mkdir(c)
        except FileExistsError: continue
        try: run(ph, n)
        except Exception as ex: print(f"{ph} {n}: FAILED {ex!r}", flush=True)
    print("ALLDONE", flush=True)
