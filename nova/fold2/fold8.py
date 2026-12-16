"""Container 8 (16 Dec, coordinator's plan after helix8): score folds by building them, not by hoping MTD finds them.
For each molecule: embed candidate folds (residue anchor atoms of pairs i,j held at 4.0-5.5 A), optimise with GFN-FF/ALPB,
keep intact ones (fs.topo_ok), RRHO free energy at 240 K for the lowest of each fold type, and compare with the unfolded
reference = minima the existing MTD runs found (not rerun):
  dE   = E(best fold) - E(lowest MTD minimum)
  dG   = G(best fold) - G(lowest MTD minimum), G = E + G_RRHO(240 K) (MTD: its top-20 with RRHO)
  dGe  = G(best fold) - G_ens, G_ens = -RT ln sum exp(-G_i/RT) over the MTD top-20 (a lower bound on the unfolded free
         energy's breadth; still no conformational entropy beyond those 20 minima)
Unweighted (U) has no meaning for a gap and is not reported.
Fold types: h3/h4/h5/h6 = helix-like with i/i+n anchor contacts, hp = hairpin (i with L-1-i), ext = extended (i/i+3 anchors
pushed apart). mPE control: h6 only (its known helix), vs ck8 + res_ctrl8 (run 1 failed only because direct ALPB opts gave poor helices; run 2 = fold8b). Aminoborane: all types, 4 sequences x 4 solvents,
vs ck/ + res2/ (old-sampler MTD, per replicate). Writes fold8.json, fold8_summary.txt, and ~/WAKE at the end.
usage: python fold8.py [ncpu]"""
import os, sys, json, gzip, glob, shutil, math, time, itertools, multiprocessing as mp, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ctrl, pipe2 as pp
from run import seqs, tag
from rdkit.Chem import AllChem, rdDistGeom
fs = pp.fs; HERE = pp.HERE; HART = 2625.4996; RT = 0.0083145 * 240.0 / HART
WD = os.path.join(pp.WORK.replace("f2work2", "f2work8"), "fold8b"); NSEED = 8   # fold8b: run 2 (both opt routes)
SOLV = ["ch2cl2", "acetone", "acetonitrile", "hexane"]
def pairs(kind, L):
    if kind.startswith("h"): n = int(kind[1:]); return [(i, i + n) for i in range(L - n)]
    if kind == "hp": return [(i, L - 1 - i) for i in range(L // 2 - 1)]
    return []
def embed(fam, q, kind, seed):
    m, bb, smi = fs.build(fam, q); L = max(r for r, _ in bb) + 1; anc = {}
    for r, a in bb: anc.setdefault(r, a)
    B = rdDistGeom.GetMoleculeBoundsMatrix(m)
    for i, j in pairs(kind, L):
        a, b = sorted((anc[i], anc[j])); B[a][b], B[b][a] = (4.6, 3.4) if fam == "mPE" else (5.5, 4.0)   # mPE: aryl stacking as helix8
    if kind == "ext":
        for i in range(L - 3):
            a, b = sorted((anc[i], anc[i + 3])); B[b][a] = max(B[b][a], 0.85 * B[a][b])
    ps = rdDistGeom.ETKDGv3(); ps.SetBoundsMat(B); ps.useRandomCoords = True; ps.randomSeed = 1000 * seed + 17
    return m, bb, L, (AllChem.EmbedMolecule(m, ps) == 0)
def opt(job):
    fam, q, kind, seed, solv = job
    d = os.path.join(WD, f"{fam}_{q}_{kind}_{seed}_{solv}"); res = os.path.join(d, "res.json")
    if os.path.exists(res): return json.load(open(res))
    shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
    m, bb, L, ok = embed(fam, q, kind, seed); out = {"job": job, "ok": False}
    if ok:
        open(os.path.join(d, "in.xyz"), "w").write(fs.xyz_block(m, m.GetConformer().GetPositions()))
        # run 1 lesson: a direct ALPB opt can land far above the gas-then-ALPB route (mPE helix: ~68 kJ/mol higher), so do both, keep the lower
        cand = []
        for route in ("direct", "gas"):
            rd_ = os.path.join(d, route); os.makedirs(rd_, exist_ok=True); shutil.copy(os.path.join(d, "in.xyz"), rd_)
            src = "in.xyz"
            if route == "gas":
                pp.sh([pp.XTB, "in.xyz", "--gfnff", "--opt"], rd_, "gas.log")
                if not os.path.exists(os.path.join(rd_, "xtbopt.xyz")): continue
                os.replace(os.path.join(rd_, "xtbopt.xyz"), os.path.join(rd_, "g.xyz")); src = "g.xyz"
            pp.sh([pp.XTB, src, "--gfnff", "--alpb", solv, "--opt"], rd_, "opt.log")
            f_ = os.path.join(rd_, "xtbopt.xyz")
            if os.path.exists(f_): cand.append((float(open(f_).read().split("\n")[1].split()[1]), f_))
        fo = os.path.join(d, "xtbopt.xyz")
        if cand: shutil.copy(min(cand)[1], fo)
        if os.path.exists(fo):
            nat = m.GetNumAtoms(); X = np.array([[float(v) for v in l.split()[1:4]] for l in open(fo).read().split("\n")[2:2 + nat]])
            C = fs.contacts(X, bb, L); tgt = pairs(kind, L)
            out = {"job": job, "ok": bool(fs.topo_ok(m, X)), "E": float(open(fo).read().split("\n")[1].split()[1]),
                   "kept": sum(1 for p in tgt if p in C), "ntgt": len(tgt), "ncont": len(C), "xyz": fo}
    json.dump(out, open(res, "w")); return out
def rrho(r):
    d = os.path.dirname(r["xyz"]); h = os.path.join(d, "hess.log")
    if not os.path.exists(h):
        shutil.copy(r["xyz"], os.path.join(d, "c.xyz")); open(os.path.join(d, "t.inp"), "w").write("$thermo\n temp=240.0\n$end\n")
        pp.sh([pp.XTB, "c.xyz", "--gfnff", "--alpb", r["job"][4], "--hess", "--input", "t.inp"], d, "hess.log")
    g = [l for l in open(h) if "G(RRHO) contrib." in l]
    return dict(r, G=None if not g else r["E"] + float(g[-1].split()[-3]))
def mtd_ref(ckdir, resdir, tg):
    """lowest MTD minimum E (absolute, from the saved piece ensembles) and the top-20 G list, for one run"""
    E = []
    for f in glob.glob(os.path.join(HERE, ckdir, tg, "opt_*.xyz.gz")):
        L = gzip.open(f, "rt").read().split("\n"); n = int(L[0])
        E += [float(L[i + 1].split()[0]) for i in range(0, len(L) - n, n + 2) if L[i].strip()]
    if not E: return None
    e0 = min(E); G = []; rf = os.path.join(HERE, resdir, tg + ".json")
    if os.path.exists(rf):
        lo = json.load(open(rf))["low"]; e0r = e0   # res 'low' energies are relative to the run's own lowest minimum = e0
        G = [e0r + (x[0] + x[2]) / HART for x in lo if len(x) > 2 and x[2] is not None]
    return {"E0": e0, "G": G}
def gaps(best, ref):
    o = {"dE": round((best["E"] - ref["E0"]) * HART, 1)}
    if best.get("G") is not None and ref["G"]:
        g0 = min(ref["G"]); ge = g0 - RT * math.log(sum(math.exp(-(g - g0) / RT) for g in ref["G"]))
        o["dG"] = round((best["G"] - g0) * HART, 1); o["dGe"] = round((best["G"] - ge) * HART, 1)
    return o
def run_set(jobs, n):
    with mp.Pool(n) as p: R = p.map(opt, jobs, chunksize=1)
    best = {}
    for r in R:
        if not (r.get("ok") and r.get("kept", 0) >= 0.5 * max(r.get("ntgt", 0), 1)): continue   # intact and fold mostly kept
        k = tuple(r["job"][:3]) + (r["job"][4],)
        if k not in best or r["E"] < best[k]["E"]: best[k] = r
    with mp.Pool(n) as p: B = p.map(rrho, list(best.values()), chunksize=1)
    return R, {tuple(b["job"][:3]) + (b["job"][4],): b for b in B}
if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 4; os.makedirs(WD, exist_ok=True); S = []; out = {}
    # 1. positive control: mPE helix (h6) vs the fixed-sampler MTD minima
    R, B = run_set([("mPE", "t" * 12, "h6", s, "acetonitrile") for s in range(1, 13)], n)   # 12 seeds as helix8
    hb = B.get(("mPE", "t" * 12, "h6", "acetonitrile"))
    ctl = {f"r{r}": gaps(hb, ref) for r in range(4) if hb and (ref := mtd_ref("ck8", "res_ctrl8", tag("mPE", 12, "acetonitrile", "t" * 12, r)))}
    passed = bool(ctl) and all(v["dE"] < 0 and v.get("dG", -1) < 0 for v in ctl.values())
    out["control"] = {"helix": hb and {k: hb[k] for k in ("E", "G", "kept", "ntgt")}, "gaps_kJ": ctl, "pass": passed,
                      "n_intact": sum(1 for r in R if r.get("ok"))}
    S.append(f"mPE control (helix vs fixed-sampler MTD, kJ/mol): {ctl} -> {'PASS' if passed else 'FAIL'}")
    json.dump(out, open(os.path.join(HERE, "fold8.json"), "w"), indent=1)
    if not passed:
        open(os.path.join(HERE, "fold8_summary.txt"), "w").write("\n".join(S) + "\n")
        open(os.path.expanduser("~/WAKE"), "w").write(time.strftime("%d.%H:%M") + " fold8: mPE control FAILED, stopped; see fold8_summary.txt\n"); sys.exit()
    # 2. aminoborane: 4 sequences x 6 fold types x NSEED x 4 solvents
    Q = seqs("aminoborane", 12)[:4]; K = ["h3", "h4", "h5", "h6", "hp", "ext"]
    R, B = run_set([("aminoborane", q, k, s, v) for q in Q for k in K for s in range(1, NSEED + 1) for v in SOLV], n)
    am = {}
    for v in SOLV:
        for q in Q:
            fold = [b for (f, qq, k, vv), b in B.items() if qq == q and vv == v and k != "ext" and b.get("G") is not None]
            if not fold: continue
            bf = min(fold, key=lambda b: b["G"]); ext = B.get(("aminoborane", q, "ext", v))
            reps = {}
            for r in range(2):
                ref = mtd_ref("ck", "res2", tag("aminoborane", 12, v, q, r))
                if ref: reps[f"r{r}"] = gaps(bf, ref)
            am.setdefault(v, {})[q] = {"best_fold": bf["job"][2], "kept": f"{bf['kept']}/{bf['ntgt']}", "gaps_kJ": reps,
                "ext_minus_bestfold_G_kJ": None if not ext or ext.get("G") is None else round((ext["G"] - bf["G"]) * HART, 1),
                "G_by_fold_kJ": {k: round((b["G"] - bf["G"]) * HART, 1) for (f, qq, k, vv), b in B.items() if qq == q and vv == v and b.get("G") is not None}}
    out["aminoborane"] = am
    # signal per solvent and weighting: spread of per-sequence mean gaps vs replicate noise (ad hoc, see HANDOFF)
    for v, D in am.items():
        for w in ("dE", "dG", "dGe"):
            mean = {q: np.mean([g[w] for g in d["gaps_kJ"].values() if w in g]) for q, d in D.items() if any(w in g for g in d["gaps_kJ"].values())}
            noise = [abs(d["gaps_kJ"]["r0"][w] - d["gaps_kJ"]["r1"][w]) for d in D.values() if all(w in d["gaps_kJ"].get(r, {}) for r in ("r0", "r1"))]
            if len(mean) < 4 or not noise: S.append(f"aminoborane {v} {w}: incomplete ({len(mean)} seqs, {len(noise)} with 2 reps)"); continue
            spread = max(mean.values()) - min(mean.values()); nz = float(np.mean(noise))
            verdict = "SEQ-DEP" if spread > 3 * nz and spread > 5 else "UNIFORM" if spread < nz else "ambiguous"
            S.append(f"aminoborane {v} {w}: per-seq mean gap {', '.join(f'{q}:{x:+.0f}' for q, x in mean.items())} kJ/mol; "
                     f"spread {spread:.0f} vs replicate noise {nz:.0f} -> {verdict}")
    out["summary"] = S
    json.dump(out, open(os.path.join(HERE, "fold8.json"), "w"), indent=1)
    open(os.path.join(HERE, "fold8_summary.txt"), "w").write("\n".join(S) + "\n")
    open(os.path.expanduser("~/WAKE"), "w").write(time.strftime("%d.%H:%M") + " fold8 done: see nova/fold2/fold8_summary.txt\n")
