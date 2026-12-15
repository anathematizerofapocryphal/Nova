"""DFT check of the sref reaction set: B3LYP-D3(BJ)/def2-TZVP single points (density fitting) on the GFN2/ALPB(CS2)
geometries, combined as  G = E_DFT(gas) + G_RRHO(GFN2, T) + Gsolv(GFN2/ALPB CS2).  UKS for open shells.
Per-species results in dft/<name>.json (restartable: SCF chkfile). Usage: python dft.py NTHREADS
Caveat: B3LYP errs low on barriers/BDEs by ~10-20 kJ/mol (REVIEW item 9); ALPB(CS2) is a proxy for S8."""
import os, sys, re, json, time
os.environ.setdefault("OMP_NUM_THREADS", sys.argv[1] if len(sys.argv) > 1 else "2")
from pyscf import gto, dft, lib
import sref
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "dft"); os.makedirs(OUT, exist_ok=True)
HART = 2625.4996
def safe(n): return re.sub(r"[^A-Za-z0-9_.=()-]", "_", n)
def xtbdata(name, T):
    d = os.path.join(HERE, f"calc_{int(T)}K", safe(name)); t = open(os.path.join(d, "xtb.out")).read()
    gr = float(re.findall(r"G\(RRHO\) contrib\.\s+(-?\d+\.\d+)", t)[-1])
    gs = float(re.findall(r"-> Gsolv\s+(-?\d+\.\d+)", t)[-1])
    return d, gr, gs
def sp(name):
    f = os.path.join(OUT, safe(name) + ".json")
    if os.path.exists(f): return json.load(open(f))
    smi, uhf = sref.spin(sref.MOLS[name]); d, _, _ = xtbdata(name, 400)
    L = open(os.path.join(d, "xtbopt.xyz")).read().split("\n"); n = int(L[0])
    mol = gto.M(atom="\n".join(L[2:2 + n]), basis="def2-tzvp", charge=sref.chg_of(smi), spin=uhf, verbose=3,
                output=os.path.join(OUT, safe(name) + ".log"), max_memory=6000)
    mf = (dft.UKS(mol) if uhf else dft.RKS(mol)).density_fit(); mf.xc = "b3lyp"; mf.disp = "d3bj"
    mf.chkfile = os.path.join(OUT, safe(name) + ".chk"); mf.max_cycle = 200; mf.conv_tol = 1e-8
    dm0 = None
    if os.path.exists(mf.chkfile):
        try: mf.init_guess = "chkfile"
        except Exception: pass
    t = time.time(); e = mf.kernel()
    r = dict(name=name, E_dft=float(e), converged=bool(mf.converged), s2=float(mf.spin_square()[0]) if uhf else 0.0,
             nao=mol.nao, wall_s=round(time.time() - t))
    json.dump(r, open(f, "w"), indent=1)
    if os.path.exists(mf.chkfile): os.remove(mf.chkfile)
    return r
def table(T):
    G = {}
    for k in sref.MOLS:
        f = os.path.join(OUT, safe(k) + ".json")
        if not os.path.exists(f): continue
        _, gr, gs = xtbdata(k, T); G[k] = json.load(open(f))["E_dft"] + gr + gs
    rows = {}
    for r, (lhs, rhs) in sref.RXNS.items():
        if all(m in G for m in list(lhs) + list(rhs)):
            rows[r] = round((sum(c * G[m] for m, c in rhs.items()) - sum(c * G[m] for m, c in lhs.items())) * HART + sref.ss_corr(lhs, rhs, T), 1)
    return rows
if __name__ == "__main__":
    order = sorted(sref.MOLS, key=lambda k: len(open(os.path.join(xtbdata(k, 400)[0], "xtbopt.xyz")).read()))
    for k in order:
        r = sp(k); print(f"{time.strftime('%H:%M')} {k}: {r['E_dft']:.6f} conv={r['converged']} {r['wall_s']} s", flush=True)
        out = {"method": "B3LYP-D3BJ/def2-TZVP//GFN2 + GFN2 RRHO + ALPB(CS2) Gsolv"}
        for T in (400, 500): out[f"dG_kJmol_{T}K"] = table(T)
        json.dump(out, open(os.path.join(HERE, "dft_rxn.json"), "w"), indent=1)
