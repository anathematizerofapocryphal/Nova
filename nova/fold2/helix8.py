"""Container 8 (16 Dec): is the mPE helix even favoured by GFN-FF/ALPB(acetonitrile)? Build helical mPE 12-mers
(ring carbons of residues i and i+6 held at 3.4-4.6 A in the RDKit embedding), optimise gas then ALPB (as ctrl.py's
fallback), and compare their energies with the lowest minima the fixed-sampler control found (ck8/opt_*). Then 50 ps of
unbiased 300 K MD from the best helix, counting i/i+6 contacts per frame. Writes helix8.json.
usage: python helix8.py [md]"""
import os, sys, json, gzip, glob, shutil, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ctrl, pipe2 as pp
from rdkit import Chem
from rdkit.Chem import AllChem, rdDistGeom
fs = pp.fs; HERE = pp.HERE; WD = os.path.join(pp.WORK.replace("f2work2", "f2work8"), "helix8")
m, bb, smi = fs.build("mPE", "t" * 12); nat = m.GetNumAtoms(); ring = {r: a for r, a in bb[::3]}
def hel(X): return sorted(c for c in fs.contacts(X, bb, 12) if c[1] - c[0] == 6)
def rd(fn): return np.array([[float(v) for v in l.split()[1:4]] for l in open(fn).read().split("\n")[2:2 + nat]])
out = json.load(open(os.path.join(HERE, "helix8.json"))) if os.path.exists(os.path.join(HERE, "helix8.json")) else {}
if "md" not in sys.argv:
    os.makedirs(WD, exist_ok=True)
    B = rdDistGeom.GetMoleculeBoundsMatrix(m)
    for i in range(6):
        a, b = sorted((ring[i], ring[i + 6])); B[a][b] = 4.6; B[b][a] = 3.4   # upper triangle = upper bound
    ps = rdDistGeom.ETKDGv3(); ps.SetBoundsMat(B); ps.useRandomCoords = True
    found = []
    for seed in range(1, 13):
        ps.randomSeed = seed
        if AllChem.EmbedMolecule(m, ps) != 0: continue
        d = os.path.join(WD, f"s{seed}"); shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
        open(os.path.join(d, "in.xyz"), "w").write(fs.xyz_block(m, m.GetConformer().GetPositions()))
        pp.sh([pp.XTB, "in.xyz", "--gfnff", "--opt"], d, "gas.log")
        if not os.path.exists(os.path.join(d, "xtbopt.xyz")): continue
        os.replace(os.path.join(d, "xtbopt.xyz"), os.path.join(d, "g.xyz"))
        pp.sh([pp.XTB, "g.xyz", "--gfnff", "--alpb", "acetonitrile", "--opt"], d, "alpb.log")
        fo = os.path.join(d, "xtbopt.xyz")
        if not os.path.exists(fo): continue
        X = rd(fo); e = float(open(fo).read().split("\n")[1].split()[1])
        found.append({"seed": seed, "E": e, "intact": bool(fs.topo_ok(m, X)), "i_i6": len(hel(X)), "xyz": fo})
        print(found[-1], flush=True)
    best = []
    for f in glob.glob(os.path.join(HERE, "ck8", "mPE_*", "opt_*.xyz.gz")):
        L = gzip.open(f, "rt").read().split("\n"); n = int(L[0])
        for i in range(0, len(L) - n, n + 2):
            if L[i].strip(): best.append(float(L[i + 1].split()[0]))
    ok = [h for h in found if h["intact"]]
    out.update({"helices": found, "sampler_min_E": min(best), "n_sampler_minima": len(best),
                "best_helix_minus_sampler_kJ": None if not ok else round((min(h["E"] for h in ok) - min(best)) * 2625.5, 1)})
    json.dump(out, open(os.path.join(HERE, "helix8.json"), "w"), indent=1)
    print("sampler min E", min(best), "best helix - sampler min (kJ/mol):", out["best_helix_minus_sampler_kJ"])
else:   # 50 ps unbiased MD from the best intact helix
    h = min((h for h in out["helices"] if h["intact"]), key=lambda h: (-h["i_i6"], h["E"]))
    d = os.path.join(WD, "md"); shutil.rmtree(d, ignore_errors=True); os.makedirs(d); shutil.copy(h["xyz"], os.path.join(d, "cur.xyz"))
    open(os.path.join(d, "md.inp"), "w").write("$md\n time=50.0\n temp=300.0\n step=1.0\n shake=0\n hmass=4\n dump=500.0\n$end\n")
    pp.sh([pp.XTB, "cur.xyz", "--gfnff", "--alpb", "acetonitrile", "--input", "md.inp", "--md"], d, "md.log")
    fr = pp.frames(os.path.join(d, "xtb.trj")) if os.path.exists(os.path.join(d, "xtb.trj")) else []
    out["md_from_helix"] = {"start_seed": h["seed"], "start_i_i6": h["i_i6"], "frames": len(fr),
        "i_i6_per_frame": [len(hel(np.array([[float(v) for v in l.split()[1:4]] for l in x[2:2 + nat]]))) for x in fr]}
    json.dump(out, open(os.path.join(HERE, "helix8.json"), "w"), indent=1); print(out["md_from_helix"])
