"""Container 8 (16 Dec): does a fold-restrained local search make G(built fold) reproducible? rrho8 found that built mPE
helices differ by up to 153 kJ/mol in G (SD 36), mostly from packing. Here 4 built helices (G_rel 0, 26, 64, 153 kJ/mol in
rrho8) each get a local search: 4 x 25 ps GFN-FF/ALPB(acetonitrile) metadynamics, pipe2 bias cycle and settings, with the 6
helix anchor distances (ring i / ring i+6) restrained by xtb $constrain (force constant 0.5) at their start values.
Then 25 evenly spaced snapshots per piece are optimised WITHOUT restraints (direct ALPB, gas-then-ALPB fallback), and we
keep intact minima with all 6 i/i+6 contacts. The lowest of each start gets RRHO at 240 K. If the 4 starts end within a
few kJ/mol of each other, the local search converges and built-fold scoring is usable. Writes local8.json and ~/WAKE."""
import os, sys, json, shutil, time, multiprocessing as mp, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ctrl, pipe2 as pp
fs = pp.fs; H = 2625.4996; W = pp.WORK.replace("f2work2", "f2work8")
STARTS = ["helix8_s5", "fold8b_mPE_tttttttttttt_h6_4_acetonitrile", "helix8_s8", "helix8_s11"]
m, bb, _ = fs.build("mPE", "t" * 12); nat = m.GetNumAtoms(); ring = {r: a for r, a in bb[::3]}
def xyz(lines): return np.array([[float(v) for v in l.split()[1:4]] for l in lines[2:2 + nat]])
def hel(X): return sum(1 for c in fs.contacts(X, bb, 12) if c[1] - c[0] == 6)
def one(src):
    d = os.path.join(W, "local8", src); os.makedirs(d, exist_ok=True); res = os.path.join(d, "res.json")
    if os.path.exists(res): return json.load(open(res))
    shutil.copy(os.path.join(W, "rrho8", src, "c.xyz"), os.path.join(d, "cur.xyz"))
    con = "$constrain\n force constant=0.5\n" + "".join(f" distance: {ring[i] + 1}, {ring[i + 6] + 1}, auto\n" for i in range(6))
    mins = []; rst = False
    for k in range(1, 5):
        f, a = pp.BIAS[(k - 1) % len(pp.BIAS)]; md = os.path.join(d, f"md{k}"); shutil.rmtree(md, ignore_errors=True); os.makedirs(md)
        shutil.copy(os.path.join(d, "cur.xyz"), md)
        if rst: shutil.copy(os.path.join(d, "mdrestart"), md)
        open(os.path.join(md, "md.inp"), "w").write(
            f"$md\n time=25.0\n temp=300.0\n step=1.0\n shake=0\n hmass=4\n dump=250.0\n restart={'true' if rst else 'false'}\n"
            f"$metadyn\n save=10\n kpush={f * 1e-3 * nat:.4f}\n alp={a}\n" + con + "$end\n")
        pp.sh([pp.XTB, "cur.xyz", "--gfnff", "--alpb", "acetonitrile", "--input", "md.inp", "--metadyn"], md, "md.log")
        fr = pp.frames(os.path.join(md, "xtb.trj")) if os.path.exists(os.path.join(md, "xtb.trj")) else []
        good = [x for x in fr if fs.topo_ok(m, xyz(x))]
        if not good: break
        open(os.path.join(d, "cur.xyz"), "w").write("\n".join(good[-1]) + "\n")
        rst = len(good) == len(fr) and len(fr) >= 95 and os.path.exists(os.path.join(md, "mdrestart"))
        if rst: shutil.copy(os.path.join(md, "mdrestart"), d)
        for j, x in enumerate(good[::max(1, -(-len(good) // 25))]):
            od = os.path.join(md, f"o{j}"); os.makedirs(od, exist_ok=True); open(os.path.join(od, "s.xyz"), "w").write("\n".join(x) + "\n")
            pp.sh([pp.XTB, "s.xyz", "--gfnff", "--alpb", "acetonitrile", "--opt"], od, "opt.log")
            fo = os.path.join(od, "xtbopt.xyz")
            if not os.path.exists(fo):
                pp.sh([pp.XTB, "s.xyz", "--gfnff", "--opt"], od, "gas.log")
                if os.path.exists(fo):
                    os.replace(fo, os.path.join(od, "g.xyz")); pp.sh([pp.XTB, "g.xyz", "--gfnff", "--alpb", "acetonitrile", "--opt"], od, "opt.log")
            if os.path.exists(fo):
                L = open(fo).read().split("\n"); X = xyz(L)
                mins.append({"E": float(L[1].split()[1]), "ok": bool(fs.topo_ok(m, X)), "hel": hel(X), "xyz": fo, "piece": k})
    keep = [r for r in mins if r["ok"] and r["hel"] == 6]
    out = {"src": src, "n_min": len(mins), "n_kept": len(keep), "best": None}
    if keep:
        b = min(keep, key=lambda r: r["E"]); hd = os.path.dirname(b["xyz"])
        shutil.copy(b["xyz"], os.path.join(hd, "c.xyz")); open(os.path.join(hd, "t.inp"), "w").write("$thermo\n temp=240.0\n$end\n")
        pp.sh([pp.XTB, "c.xyz", "--gfnff", "--alpb", "acetonitrile", "--hess", "--input", "t.inp"], hd, "hess.log")
        g = [l for l in open(os.path.join(hd, "hess.log")) if "G(RRHO) contrib" in l]
        out["best"] = dict(b, G=None if not g else b["E"] + float(g[-1].split()[-3]))
    json.dump(out, open(res, "w")); return out
if __name__ == "__main__":
    R0 = {r["src"]: r for r in json.load(open(os.path.join(pp.HERE, "rrho8.json")))["all"]}
    with mp.Pool(4) as p: R = p.map(one, STARTS, chunksize=1)
    B = [r for r in R if r["best"] and r["best"]["G"] is not None]
    e0 = min(r["best"]["E"] for r in B); g0 = min(r["best"]["G"] for r in B); E0 = min(R0[s]["E"] for s in STARTS)
    S = {r["src"][:24]: {"start_E_rel": round((R0[r["src"]]["E"] - E0) * H, 1), "after_E_rel": round((r["best"]["E"] - E0) * H, 1),
                         "after_G_rel": round((r["best"]["G"] - g0) * H, 1), "kept": r["n_kept"]} for r in B}
    spread = {"E": round((max(r["best"]["E"] for r in B) - e0) * H, 1), "G": round((max(r["best"]["G"] for r in B) - g0) * H, 1)}
    json.dump({"per_start": S, "spread_after_kJ": spread, "raw": R}, open(os.path.join(pp.HERE, "local8.json"), "w"), indent=1)
    open(os.path.expanduser("~/WAKE"), "w").write(time.strftime("%d.%H:%M") + f" local8 done: spread after local search {spread} kJ/mol (before: E 153, G 153)\n")
