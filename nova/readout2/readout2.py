"""Metal readout in non-NH3 solvents (WS3, 14 Dec). Same protocol as inorganic/readout.py, with the solvent ligand,
eps and T as parameters:  [M(S)n]^z + L -> [M(S)(n-1)L] + S(liquid)   (RT ln[S] omitted, as in the NH3 table)
GFN2-xTB opt + RRHO at T (ALPB proxy solvent), M06-2X/def2-TZVP gas + IEF-PCM(eps, def2-SVP).
H2SO4: parent carries z HSO4- counter-ligands (M(HSO4)z(H2SO4)n-z); the letter replaces one neutral H2SO4.
Cluster-continuum for anionic letters (charge on the free letter changes on binding): free letter computed as
L-(S)k (k=2) and the cycle  L-(S)k + M(S)n -> ML + S + (S)k  with (S)k at -RT ln([S]/k) (Bryantsev 2008).
Usage: python readout2.py   (claims; run one copy per core; JSON per species in readout2/out/)"""
import json, os, sys, time, re, shutil
import numpy as np
sys.path.insert(0, "/home/user/nova/inorganic")
import readout as R
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "out"); os.makedirs(OUT, exist_ok=True)
R.LIGANDS.update({"H2S": ("S", 0, 0), "SO2": ("O=S=O", 0, 0), "HF": ("F", 0, 0),
                  "H2SO4": ("OS(=O)(=O)O", 2, 0), "HSO4-": ("OS(=O)(=O)[O-]", 4, -1)})
# solvent: ligand, eps, T(K), ALPB proxy, liquid molarity, contact atom of solvent toward an anion (H-donor or S)
SOLV = {"H2S": ("H2S", 9.3, 200.0, "ch2cl2", 28.0, "H"), "SO2": ("SO2", 15.0, 240.0, "acetone", 23.0, "S"),
        "HF": ("HF", 84.0, 273.0, "water", 50.0, "H"), "H2SO4": ("H2SO4", 100.0, 298.0, "water", 18.7, "H")}
METALS = ["Mg", "Zn", "Cu", "Ca"]
LETTERS = ["acetate", "MeS-", "imidazole", "HS-", "AcOH", "MeSH"]
ANIONS = ["acetate", "MeS-", "HS-"]
K = 2


def place(core_s, core_X, donor, solv, k, seed):
    """put k solvent molecules around atom `donor` of a core, contact atom (H or S) 2.0/2.7 A from it"""
    rng = np.random.default_rng(seed); s, X = list(core_s), [x for x in core_X]
    cont = SOLV[solv][5]; used = []
    for i in range(k):
        while True:
            v = rng.normal(size=3); v /= np.linalg.norm(v)
            if all(np.dot(v, u) < 0.3 for u in used): break
        used.append(v)
        fs, F, lp, d, _ = R.frag(SOLV[solv][0])
        c = [j for j, a in enumerate(fs) if a == cont][0]
        F = F - F[c]
        ax = F[d] - F[c] if c != d else lp
        ax = ax / np.linalg.norm(ax) if np.linalg.norm(ax) > 1e-6 else np.array([0, 0, 1.0])
        Rm = R.rot_to(ax, v)                                # contact atom nearest the core, rest pointing away
        F = (Rm @ F.T).T + core_X[donor] + v * (2.0 if cont == "H" else 2.7)
        s += fs; X += list(F)
    return s, np.array(X)


def geom(name):
    """returns syms, X, charge, upe, alpb-solvent key. Names:
    L:<solv>:<lig> free ligand | K:<solv>:<lig or ->  lig-(S)k cluster ('-' = (S)k alone) | C:<solv>:<M>:<lig>"""
    p = name.split(":"); solv = p[1]
    if p[0] == "L":
        s, X, lp, d, q = R.frag(p[2]); return [s], [X], q, 0, solv
    if p[0] == "K":
        lig = SOLV[solv][0] if p[2] == "-" else p[2]; kk = K - 1 if p[2] == "-" else K
        s, X, lp, d, q = R.frag(lig)
        G = [place(s, X, d, solv, kk, sd) for sd in (1, 2, 3)]
        return [g[0] for g in G], [g[1] for g in G], q, 0, solv
    M, lig = p[2], p[3]
    q0, upe, cn, r = R.METALS[M]
    ncount = q0 if solv == "H2SO4" else 0
    syms, X, q = [M], [np.zeros(3)], q0
    for k, dv in enumerate(R.dirs(cn)):
        nm = (lig if lig != "S" else SOLV[solv][0]) if k == 0 else ("HSO4-" if k <= ncount else SOLV[solv][0])
        s, F, lp, d, ql = R.frag(nm)
        Rm = R.rot_to(lp, -dv)
        rr = r + (0.25 if s[d] in ("S", "Cl") else 0.0) + (0.1 if s[d] == "F" else 0.0)
        F = (Rm @ F.T).T + dv * rr
        syms += s; X += list(F); q += ql
    return [syms], [np.array(X)], q, upe, solv


def species(name):
    fn = os.path.join(OUT, name.replace(":", "_") + ".json")
    if os.path.exists(fn): return
    t0 = time.time(); wd = os.path.join(OUT, "w_" + name.replace(":", "_")); os.makedirs(wd, exist_ok=True)
    S, Xs, q, upe, solv = geom(name)
    eps, T, alpb = SOLV[solv][1], SOLV[solv][2], SOLV[solv][3]
    extra = f"--chrg {q} --uhf {upe} --alpb {alpb}"
    open(os.path.join(wd, "o.inp"), "w").write("$opt\n engine=lbfgs\n maxcycle=800\n$end\n")
    best = None
    bf = os.path.join(wd, "best.json")                       # checkpoint: finished xTB opt stage (15 Dec)
    if os.path.exists(bf):
        b = json.load(open(bf)); best = (b[0], b[1], np.array(b[2])); S, Xs = [], []
    for i, (s, X) in enumerate(zip(S, Xs)):
        if len(s) == 1: best = (0.0, s, X); break
        R.wxyz(os.path.join(wd, f"s{i}.xyz"), s, X)
        out = R.xtb(f"s{i}.xyz --opt tight --input o.inp {extra} --namespace o{i}", wd)
        m = re.findall(r"TOTAL ENERGY\s+(-?\d+\.\d+)", out)
        if not m: continue
        e = float(m[-1]); s2, X2 = R.rxyz(os.path.join(wd, f"o{i}.xtbopt.xyz"))
        if best is None or e < best[0]: best = (e, s2, X2)
    json.dump([best[0], list(best[1]), np.asarray(best[2]).tolist()], open(bf, "w"))
    _, s, X = best
    G, nimag = 0.0, 0
    if len(s) > 1:
        R.wxyz(os.path.join(wd, "b.xyz"), s, X)
        open(os.path.join(wd, "t.inp"), "w").write(f"$thermo\n temp={T:.2f}\n$end\n")
        hf = os.path.join(wd, "hess.out")
        if os.path.exists(hf): out = open(hf).read()
        else:
            out = R.xtb(f"b.xyz --hess --input t.inp {extra} --namespace h", wd); open(hf, "w").write(out)
        G = None
        for line in out.splitlines():
            pp = line.split()
            if len(pp) >= 5 and pp[0] == f"{T:.2f}": G = float(pp[4])
        m = re.search(r"# imaginary freq\.\s+(\d+)", out)
        if m: nimag = int(m.group(1))
    bound = cn_now = None
    if name.startswith("C:"):
        lig = name.split(":")[3]
        if lig != "S":
            d = R.LIGANDS[lig][1]; bound = float(np.linalg.norm(X[1 + d] - X[0]))
        rr = np.linalg.norm(X[1:] - X[0], axis=1)
        cn_now = int(sum((rr < 2.9) & np.array([a not in ("H", "C") for a in s[1:]])))
    R.EPS = eps
    e = R.dft(s, X, q, upe, wd)
    Gr = G if G is not None else float("nan")
    json.dump(dict(name=name, solvent=solv, T=T, eps=eps, charge=q, upe=upe, nimag=nimag, donor_M_dist=bound,
                   cn_now=cn_now, G_rrho=Gr, **e, G=(e["E_tz"] + e["dG_pcm"] + Gr) * R.HART, sec=time.time() - t0,
                   syms=s, X=np.asarray(X).tolist()), open(fn, "w"), indent=1)
    shutil.rmtree(wd, ignore_errors=True)
    print(f"{name}: done {time.time()-t0:.0f}s conv={e['conv']} nimag={nimag} dM={bound} CN={cn_now}", flush=True)


# REVIEW_14Dec (container 3): species that cannot exist are dropped before the queue reaches them.
# H2SO4: all complexes dropped (letters protonated/oxidised, Cu(I) oxidised; ~1000 TZVP functions per job).
# HF: Ca only (MgF2, ZnF2, CuF2 insoluble), neutral letters only, all labelled FORMAL (real leaving ligand is F-/HF2-).
# SO2: S letters dropped (Claus reaction / SO2 adducts); imidazole FORMAL (SO2 adduct).  H2S: MeS- FORMAL (-> MeSH + HS-).
PLAN = {"H2S": (METALS, LETTERS), "SO2": (METALS, ["acetate", "imidazole", "AcOH"]),
        "HF": (["Ca"], ["imidazole", "AcOH", "MeSH"])}
FORMAL = {("H2S", "MeS-"), ("SO2", "imidazole"), ("HF", "imidazole"), ("HF", "AcOH"), ("HF", "MeSH")}


def jobs():
    J = []
    for sv, (Ms, Ls) in PLAN.items():
        J += [f"L:{sv}:{sv}"] + [f"L:{sv}:{l}" for l in Ls]
        an = [a for a in ANIONS if a in Ls]
        if an: J += [f"K:{sv}:-"] + [f"K:{sv}:{a}" for a in an]
        J += [f"C:{sv}:{M}:S" for M in Ms]
        for l in Ls: J += [f"C:{sv}:{M}:{l}" for M in Ms]
    return J


if __name__ == "__main__":
    if os.path.exists("/tmp/ws3_no_readout2"): sys.exit(0)  # other-solvent jobs handed to container 10
    J = jobs() if len(sys.argv) < 2 else sys.argv[1:]
    for j in J:
        fn = os.path.join(OUT, j.replace(":", "_") + ".json")
        if os.path.exists(fn): continue
        cl = os.path.join(OUT, "claim_" + j.replace(":", "_"))
        try: os.mkdir(cl)
        except FileExistsError:                              # C10 (15 Dec): take over claims of dead slots
            try: pid = int(open(os.path.join(cl, "pid")).read()); os.kill(pid, 0); continue
            except ProcessLookupError: pass                  # owner gone: its checkpoints resume below
            except Exception: continue                       # no pid yet (claim being made) or not ours to judge
            try: os.rename(cl, cl + f".stale{os.getpid()}"); os.mkdir(cl)
            except OSError: continue                         # another slot won the takeover
            shutil.rmtree(cl + f".stale{os.getpid()}", ignore_errors=True)
        open(os.path.join(cl, "pid"), "w").write(str(os.getpid()))
        try: species(j)
        except Exception as ex: print(f"{j}: FAILED {ex!r}", flush=True)
    print("ALLDONE", flush=True)
