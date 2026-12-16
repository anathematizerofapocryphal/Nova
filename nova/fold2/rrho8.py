"""Container 8 (16 Dec): how noisy is G(built fold)? RRHO (240 K, ALPB acetonitrile) for all 24 built mPE helices
(helix8 s1-s12 and fold8b seeds 1-12), with E and i/i+6 contacts. If the seed-to-seed spread of G among good helices is
larger than the helix-vs-MTD gap (~10-20 kJ/mol), "G(best built fold)" can't be used as a score without a local
search around each fold. Writes rrho8.json and ~/WAKE."""
import os, sys, json, glob, shutil, time, multiprocessing as mp, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ctrl, pipe2 as pp
fs = pp.fs; H = 2625.4996; W = pp.WORK.replace("f2work2", "f2work8")
m, bb, _ = fs.build("mPE", "t" * 12); nat = m.GetNumAtoms()
F = sorted(glob.glob(f"{W}/helix8/s*/xtbopt.xyz")) + sorted(glob.glob(f"{W}/fold8b/mPE_*/xtbopt.xyz"))
def one(f):
    d = os.path.join(W, "rrho8", f.split("/")[-3] + "_" + f.split("/")[-2]); os.makedirs(d, exist_ok=True)
    shutil.copy(f, os.path.join(d, "c.xyz")); open(os.path.join(d, "t.inp"), "w").write("$thermo\n temp=240.0\n$end\n")
    if not os.path.exists(os.path.join(d, "hess.log")) or "G(RRHO) contrib" not in open(os.path.join(d, "hess.log")).read():
        pp.sh([pp.XTB, "c.xyz", "--gfnff", "--alpb", "acetonitrile", "--hess", "--input", "t.inp"], d, "hess.log")
    L = open(f).read().split("\n"); X = np.array([[float(v) for v in l.split()[1:4]] for l in L[2:2 + nat]])
    g = [l for l in open(os.path.join(d, "hess.log")) if "G(RRHO) contrib" in l]
    e = float(L[1].split()[1]); grr = float(g[-1].split()[-3]) if g else None
    nimag = sum(1 for l in open(os.path.join(d, "hess.log")) if "imag" in l.lower())
    return {"src": d.split("/")[-1], "E": e, "Grrho": grr, "G": None if grr is None else e + grr, "intact": bool(fs.topo_ok(m, X)),
            "i_i6": sum(1 for c in fs.contacts(X, bb, 12) if c[1] - c[0] == 6)}
if __name__ == "__main__":
    with mp.Pool(4) as p: R = p.map(one, F, chunksize=1)
    good = [r for r in R if r["intact"] and r["i_i6"] == 6 and r["G"] is not None]
    e0 = min(r["E"] for r in good); g0 = min(r["G"] for r in good)
    for r in R:
        r["E_rel_kJ"] = round((r["E"] - e0) * H, 1); r["G_rel_kJ"] = None if r["G"] is None else round((r["G"] - g0) * H, 1)
    Es = np.array([r["E_rel_kJ"] for r in good]); Gs = np.array([r["G_rel_kJ"] for r in good])
    S = {"n_good_6of6": len(good), "E_spread_kJ": round(float(Es.max() - Es.min()), 1), "G_spread_kJ": round(float(Gs.max() - Gs.min()), 1),
         "G_sd_kJ": round(float(Gs.std()), 1), "corr_E_G": round(float(np.corrcoef(Es, Gs)[0, 1]), 2),
         "best_G_src": min(good, key=lambda r: r["G"])["src"], "best_E_src": min(good, key=lambda r: r["E"])["src"]}
    json.dump({"summary": S, "all": sorted(R, key=lambda r: r["E"])}, open(os.path.join(pp.HERE, "rrho8.json"), "w"), indent=1)
    open(os.path.expanduser("~/WAKE"), "w").write(time.strftime("%d.%H:%M") + f" rrho8 done: {S}\n")
