"""Cryo links: dative (Lewis acid-base) bonds form with no barrier, so at 77-184 K they are the obvious reversible link.
dG_diss(T) = G(acid) + G(base) - G(adduct), 1 M standard state, in N2 77 K / CH4 94 & 111 K / C2H6 184 K (PCM eps).
Method: GFN2 geometry + GFN2 RRHO at T; B3LYP-D3BJ/def2-TZVP gas + PCM(def2-SVP) solvation.
Validation: gas-phase dH(298) of Me3N-BMe3 (exp 73.6) and Me3P-BMe3 (exp 69.0) kJ/mol (H.C. Brown).
Compare with copy-cycle windows (copycycle.req, L=3760): dG_diss >= G_dec_min and ddG between letters >= ddG_min.
One JSON per species in dative/; resumable; each species takes minutes."""
import os, sys, json, subprocess, re, math
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "dative"); os.makedirs(OUT, exist_ok=True)
XTB = "/tmp/claude-0/s/494505667444/scratchpad/tools/xtb-dist/bin/xtb"
R = 8.314462618e-3; H2KJ = 2625.4996
COND = {"gas298": (298.15, 1.0), "N2_77": (77.0, 1.433), "CH4_94": (94.0, 1.70), "CH4_111": (111.7, 1.676),
        "C2H6_94": (94.0, 1.94), "C2H6_184": (184.0, 1.77)}
ACID = {"BH3": "[BH3]", "BMe3": "CB(C)C", "BF3": "FB(F)F", "AlMe3": "C[Al](C)C", "GaMe3": "C[Ga](C)C"}
BASE = {"NMe3": "CN(C)C", "PMe3": "CP(C)C", "SMe2": "CSC", "MeCN": "CC#N", "OMe2": "COC"}
ADD = {"BH3": "[BH3-]", "BMe3": "[B-](C)(C)C", "BF3": "[B-](F)(F)F", "AlMe3": "[Al-](C)(C)C", "GaMe3": "[Ga-](C)(C)C"}
BADD = {"NMe3": "C[N+](C)(C){}", "PMe3": "C[P+](C)(C){}", "SMe2": "C[S+](C){}", "MeCN": "CC#[N+]{}", "OMe2": "C[O+](C){}"}

def species():
    S = dict(ACID); S.update(BASE)
    for a in ACID:
        for b in BASE:
            S[f"{b}-{a}"] = BADD[b].format(ADD[a])
    return S

def xtb(args, wd):
    r = subprocess.run(["bash", "-c", f"ulimit -s unlimited; {XTB} {args}"], cwd=wd, capture_output=True, text=True,
                       env=dict(os.environ, OMP_NUM_THREADS="1"))
    return r.stdout

def wxyz(p, sy, X):
    open(p, "w").write(f"{len(sy)}\n\n" + "".join(f"{s} {x:.6f} {y:.6f} {z:.6f}\n" for s, (x, y, z) in zip(sy, X)))

def rxyz(p):
    L = open(p).read().split("\n"); n = int(L[0])
    return [l.split()[0] for l in L[2:2 + n]], np.array([[float(v) for v in l.split()[1:4]] for l in L[2:2 + n]])

def calc(name, smi):
    out = os.path.join(OUT, name + ".json")
    if os.path.exists(out):
        return json.load(open(out))
    wd = os.path.join(OUT, "w_" + name); os.makedirs(wd, exist_ok=True)
    part = os.path.join(wd, "calc.part.json"); P = json.load(open(part)) if os.path.exists(part) else {}   # survives container restarts
    def save():
        json.dump(P, open(part + ".tmp", "w")); os.replace(part + ".tmp", part)
    if "X" not in P:
        geom_thermo(name, smi, wd, P); save()
    sy, X, G, H298, nimag = P["sy"], np.array(P["X"]), P["G"], P["H298"], P["nimag"]
    from pyscf import gto, dft, lib
    lib.num_threads(1)
    if "E_tz" not in P:
        mol = gto.M(atom=[(s, tuple(x)) for s, x in zip(sy, X)], basis="def2-tzvp", verbose=0, spin=0)
        mf = dft.RKS(mol).density_fit(); mf.xc = "b3lyp"; mf.disp = "d3bj"; mf.conv_tol = 1e-9
        chk = os.path.join(wd, "tz.chk"); dm = None
        if os.path.exists(chk):
            try:
                dm = mf.from_chk(chk)
            except Exception:
                dm = None
        mf.chkfile = chk; P["E_tz"] = mf.kernel(dm)
        if not mf.converged:
            raise RuntimeError("TZ SCF not converged")
        save()
    if os.path.exists(os.path.join(wd, "tz.chk")):
        os.remove(os.path.join(wd, "tz.chk"))
    dpcm = P.setdefault("dpcm", {})
    if any(c not in dpcm for c in COND):
        mols = gto.M(atom=[(s, tuple(x)) for s, x in zip(sy, X)], basis="def2-svp", verbose=0)
        ms = dft.RKS(mols).density_fit(); ms.xc = "b3lyp"; E_svp = ms.kernel(); dm0 = ms.make_rdm1()
        for c, (T, eps) in COND.items():
            if c in dpcm:
                continue
            if eps == 1.0:
                dpcm[c] = 0.0; continue
            mp = dft.RKS(mols).density_fit().PCM(); mp.xc = "b3lyp"; mp.with_solvent.method = "IEF-PCM"; mp.with_solvent.eps = eps
            dpcm[c] = mp.kernel(dm0) - E_svp; save()
    d = dict(name=name, smi=smi, E_tz=P["E_tz"], dpcm=dpcm, G_rrho=G, H_rrho_298=H298, nimag=nimag)
    json.dump(d, open(out, "w"), indent=1)
    return d

def geom_thermo(name, smi, wd, P):
    m = Chem.AddHs(Chem.MolFromSmiles(smi)); AllChem.EmbedMolecule(m, randomSeed=7)
    try:
        AllChem.UFFOptimizeMolecule(m)
    except Exception:
        pass
    wxyz(os.path.join(wd, "s.xyz"), [a.GetSymbol() for a in m.GetAtoms()], m.GetConformer().GetPositions())
    xtb("s.xyz --opt tight", wd)
    for it in range(4):   # push off saddle points (e.g. methyl rotors): reoptimize from the displaced geometry xtb writes
        hf = os.path.join(wd, "xtbhess.xyz")
        if os.path.exists(hf):
            os.remove(hf)
        o = xtb("xtbopt.xyz --hess", wd)
        if not os.path.exists(hf):
            break
        os.replace(hf, os.path.join(wd, "s.xyz")); xtb("s.xyz --opt vtight", wd)
    sy, X = rxyz(os.path.join(wd, "xtbopt.xyz"))
    G = {}; H298 = None
    for c, (T, eps) in COND.items():
        open(os.path.join(wd, "t.inp"), "w").write(f"$thermo\n temp={T}\n$end\n")
        o = xtb("xtbopt.xyz --hess --input t.inp", wd)
        for line in o.splitlines():
            p = line.split()
            if len(p) >= 5 and p[0] == f"{T:.2f}":
                G[c] = float(p[4]) if p[4] != "" else None
                if c == "gas298":
                    H298 = float(p[2]) if len(p) > 2 else None
        nimag = len(re.findall(r"significant imaginary", o))
    P.update(sy=list(sy), X=np.asarray(X).tolist(), G=G, H298=H298, nimag=nimag)

def report():
    import copycycle as Cc
    S = species(); D = {k: json.load(open(os.path.join(OUT, k + ".json"))) for k in S if os.path.exists(os.path.join(OUT, k + ".json"))}
    win = {c: Cc.req(T, 3760, tau_clim_yr=1e5) for c, (T, eps) in COND.items() if c != "gas298"}
    print("dG_diss (kJ/mol, 1 M); window: G_dec_min (copy-cycle, L 3760, 1e5-yr climate)")
    print("pair            " + "  ".join(f"{c:>9s}" for c in COND))
    print("window          " + "  ".join(f"{'':>9s}" if c == "gas298" else f"{win[c]['G_dec_min_at_Glig_max']:9.0f}" for c in COND))
    for a in ACID:
        for b in BASE:
            k = f"{b}-{a}"
            if not all(x in D for x in (k, a, b)):
                continue
            row = []
            for c, (T, eps) in COND.items():
                g = lambda s: (D[s]["E_tz"] + D[s]["dpcm"][c] + D[s]["G_rrho"][c]) * H2KJ
                dG = g(a) + g(b) - g(k) + R * T * math.log(0.0831446 * T)   # 1 bar -> 1 M: one extra particle on dissociation, so +RT ln(RT/p0)
                row.append(dG)
            dH = (D[a]["E_tz"] + D[b]["E_tz"] - D[k]["E_tz"] + D[a]["H_rrho_298"] + D[b]["H_rrho_298"] - D[k]["H_rrho_298"]) * H2KJ
            print(f"{k:15s} " + "  ".join(f"{v:9.1f}" for v in row) + f"   dH298gas {dH:6.1f}" + ("  imag!" if D[k]["nimag"] else ""))

if __name__ == "__main__":
    if sys.argv[1:] == ["report"]:
        report(); sys.exit()
    S = species()
    for k, smi in S.items():
        lock = os.path.join(OUT, "claim_" + k)
        if os.path.exists(os.path.join(OUT, k + ".json")):
            continue
        try:
            os.mkdir(lock)
        except FileExistsError:
            continue
        try:
            calc(k, smi); print("done", k, flush=True)
        except Exception as e:
            print("FAIL", k, e, flush=True)
        finally:
            os.rmdir(lock)
