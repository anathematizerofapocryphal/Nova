"""Container 8 (16 Dec), the coordinator's one deciding diagnostic: do better energies + quasi-harmonic free energies make
the built-fold gap resolvable? 8 structures: the 4 local8 helices (best minimum per start) + the 4 lowest distinct MTD minima
of the fixed-sampler control (ck8, all replicates). Each is re-optimised GFN-FF/ALPB(acetonitrile) --opt vtight, checked for
topology, helix contacts and imaginary modes, then:
  E_FF   GFN-FF/ALPB energy (vtight)
  E_G2   GFN2-xTB/ALPB(acetonitrile) single point at that geometry
  G50 / G100  GFN-FF Hessian, Grimme mRRHO at 240 K with rotor cutoff sthr = 50 cm-1 (xtb default) or 100 cm-1
Gaps (lowest helix - lowest MTD minimum) for E_FF, E_G2, E_FF+G100, E_G2+G100 (and G50), and the spread within the helix set
as the error bar. Structures with imaginary modes after vtight are excluded. DFT not run (302 atoms: hours per structure).
Writes gdiag8.json and ~/WAKE."""
import os, sys, json, glob, gzip, shutil, time, multiprocessing as mp, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ctrl, pipe2 as pp
fs = pp.fs; H = 2625.4996; W = pp.WORK.replace("f2work2", "f2work8"); D0 = os.path.join(W, "gdiag8")
m, bb, _ = fs.build("mPE", "t" * 12); nat = m.GetNumAtoms()
def S():
    out = []
    for f in sorted(glob.glob(os.path.join(W, "local8", "*", "res.json"))):
        r = json.load(open(f))
        if r.get("best"): out.append(("helix_" + r["src"][:20], open(r["best"]["xyz"]).read()))
    mins = []
    for f in glob.glob(os.path.join(pp.HERE, "ck8", "mPE_*", "opt_*.xyz.gz")):
        L = gzip.open(f, "rt").read().split("\n"); n = int(L[0])
        mins += [(float(L[i + 1].split()[0]), "\n".join(L[i:i + n + 2])) for i in range(0, len(L) - n, n + 2) if L[i].strip()]
    mins.sort(key=lambda x: x[0]); pick = []
    for e, x in mins:
        if all(abs(e - p[0]) > 2e-5 for p in pick): pick.append((e, x))
        if len(pick) == 4: break
    return out + [(f"mtd_{i}", x + "\n") for i, (e, x) in enumerate(pick)]
def thermo(d, xyz, sthr):
    hd = os.path.join(d, f"h{sthr}"); os.makedirs(hd, exist_ok=True); shutil.copy(xyz, os.path.join(hd, "c.xyz"))
    open(os.path.join(hd, "t.inp"), "w").write(f"$thermo\n temp=240.0\n sthr={sthr}.0\n$end\n")
    pp.sh([pp.XTB, "c.xyz", "--gfnff", "--alpb", "acetonitrile", "--hess", "--input", "t.inp"], hd, "hess.log")
    t = open(os.path.join(hd, "hess.log")).read()
    g = [l for l in t.split("\n") if "G(RRHO) contrib" in l]; im = [l for l in t.split("\n") if "# imaginary freq." in l]
    return (float(g[-1].split()[-3]) if g else None), (int(im[-1].split()[-2]) if im else None)
def one(job):
    name, xyz = job; d = os.path.join(D0, name); shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
    open(os.path.join(d, "s.xyz"), "w").write(xyz)
    pp.sh([pp.XTB, "s.xyz", "--gfnff", "--alpb", "acetonitrile", "--opt", "vtight"], d, "opt.log")
    fo = os.path.join(d, "xtbopt.xyz")
    if not os.path.exists(fo): return {"name": name, "ok": False, "why": "vtight opt failed"}
    L = open(fo).read().split("\n"); X = np.array([[float(v) for v in l.split()[1:4]] for l in L[2:2 + nat]])
    r = {"name": name, "E_FF": float(L[1].split()[1]), "intact": bool(fs.topo_ok(m, X)),
         "i_i6": sum(1 for c in fs.contacts(X, bb, 12) if c[1] - c[0] == 6)}
    sd = os.path.join(d, "g2"); os.makedirs(sd); shutil.copy(fo, os.path.join(sd, "c.xyz"))
    pp.sh([pp.XTB, "c.xyz", "--gfn", "2", "--alpb", "acetonitrile", "--sp"], sd, "sp.log")
    e2 = [l for l in open(os.path.join(sd, "sp.log")) if "TOTAL ENERGY" in l]
    r["E_G2"] = float(e2[-1].split()[3]) if e2 else None
    r["G50"], r["nimag"] = thermo(d, fo, 50); r["G100"], _ = thermo(d, fo, 100)
    r["ok"] = r["intact"] and r["nimag"] == 0 and None not in (r["E_G2"], r["G50"], r["G100"])
    return r
if __name__ == "__main__":
    os.makedirs(D0, exist_ok=True)
    with mp.Pool(4) as p: R = p.map(one, S(), chunksize=1)
    ok = [r for r in R if r.get("ok")]; hx = [r for r in ok if r["name"].startswith("helix") and r["i_i6"] >= 5]
    md = [r for r in ok if r["name"].startswith("mtd")]
    M = {"E_FF": lambda r: r["E_FF"], "E_G2": lambda r: r["E_G2"], "E_FF+G50": lambda r: r["E_FF"] + r["G50"],
         "E_FF+G100": lambda r: r["E_FF"] + r["G100"], "E_G2+G50": lambda r: r["E_G2"] + r["G50"], "E_G2+G100": lambda r: r["E_G2"] + r["G100"]}
    out = {"n_ok": len(ok), "n_helix": len(hx), "n_mtd": len(md), "measures": {}}
    for k, f in M.items():
        if hx and md:
            hv = [f(r) for r in hx]; mv = [f(r) for r in md]
            out["measures"][k] = {"gap_kJ": round((min(hv) - min(mv)) * H, 1), "helix_spread_kJ": round((max(hv) - min(hv)) * H, 1),
                                  "mtd_spread_kJ": round((max(mv) - min(mv)) * H, 1)}
    out["structures"] = R
    json.dump(out, open(os.path.join(pp.HERE, "gdiag8.json"), "w"), indent=1)
    short = {k: (v["gap_kJ"], v["helix_spread_kJ"]) for k, v in out["measures"].items()}
    open(os.path.expanduser("~/WAKE"), "w").write(time.strftime("%d.%H:%M") + f" gdiag8 done: ok {len(ok)}/8 (helix {len(hx)}, mtd {len(md)}); (gap, helix spread) kJ: {short}\n")
