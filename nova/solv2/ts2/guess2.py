"""Bond-checked TS guesses for HF solvolysis (HF relay), xTB. Model = the true phosphoramidate COP(=O)(OC)NC, which has
both links. Start complexes whose bonds differ from the intended reactant are rejected (the old soft_scan accepted a
rearranged molecule for P-N). Scan: F-P closing and relay H -> leaving atom closing together; everything else is free.
Usage: python guess2.py <HF_PN2|HF_POC2> [nseeds] -> work_tsopt/<name>/{r.xtbopt.xyz,ts_guess.xyz,scan2.json}"""
import sys, os, json, re, numpy as np
from concurrent.futures import ThreadPoolExecutor
import barrier as B, conn
M = "COP(=O)(OC)NC"
B.REACTIONS["HF_PN2"] = ("F", M, "subst:[P:1][N:2]C", 1)
B.REACTIONS["HF_POC2"] = ("F", M, "subst:[P:1][O:2]C", 1)

def sp(f, wd, ns):
    return float(re.findall(r"TOTAL ENERGY\s+(-?\d+\.\d+)", B.xtb(f"{f} --sp --namespace {ns}", wd))[-1])

def opt(f, wd, ns, cons, k):
    open(f"{wd}/{ns}.inp", "w").write(f"$constrain\n force constant={k}\n" + "".join(f" distance: {i+1}, {j+1}, {d:.3f}\n" for i, j, d in cons) + "$end\n$opt\n engine=lbfgs\n$end\n")
    B.xtb(f"{f} --opt --input {ns}.inp --namespace {ns}", wd); return f"{ns}.xtbopt.xyz"

def one(name, seed, wd0):
    wd = f"{wd0}/g{seed}"; os.makedirs(wd, exist_ok=True)
    rm, pm, (f0, x), form, brk = B.build(*B.REACTIONS[name]); L = brk[1][1]; h1, sF, sH = form[1][0], form[1][1], form[2][0]
    MR, MP = conn.mol_bonds(rm), conn.mol_bonds(pm)
    s, X = B.embed(rm, seed); B.write_xyz(f"{wd}/r0.xyz", s, X)
    f = opt("r0.xyz", wd, "a", [(f0, x, 3.4), (h1, sF, 1.8), (sH, L, 1.9)], 0.02)
    f = opt(f, wd, "b", [(f0, x, 2.9), (h1, sF, 1.6), (sH, L, 1.7)], 0.05)
    _, X, _ = B.read_xyz(f"{wd}/{f}")
    if conn.bonds(s, X) != MR:
        return dict(seed=seed, ok=False, why="wrong bonds at start")
    d0 = [float(np.linalg.norm(X[f0] - X[x])), float(np.linalg.norm(X[sH] - X[L]))]
    E, D = [sp(f, wd, "e0")], []; files = [f]
    for i in range(1, 17):
        t = i / 16; f = opt(f, wd, f"s{i}", [(f0, x, d0[0] + t * (1.60 - d0[0])), (sH, L, d0[1] + t * (1.02 - d0[1]))], 1.0)
        E.append(sp(f, wd, f"e{i}")); files.append(f)
    _, Y, _ = B.read_xyz(f"{wd}/{f}"); eb = conn.bonds(s, Y); core = {tuple(sorted(q)) for q in [(f0, x), (sH, L)]}
    k = int(np.argmax(E)); _, G, _ = B.read_xyz(f"{wd}/{files[k]}"); d = lambda i, j: round(float(np.linalg.norm(G[i] - G[j])), 2)
    spect_ok = (MR & MP) <= eb and not (eb - MR - MP)
    return dict(seed=seed, ok=bool(core <= eb and spect_ok and 0 < k < 16), k=k, E0=E[0], barrier_kJ=round((E[k] - E[0]) * 2625.5, 1),
                prof=[round((e - E[0]) * 2625.5) for e in E], guess=dict(FX=d(f0, x), XL=d(x, L), HL=d(sH, L), H1F2=d(h1, sF), F1H1=d(f0, h1), F2H2=d(sF, sH)),
                endXL=round(float(np.linalg.norm(Y[x] - Y[L])), 2), start=f"{wd}/{files[0]}", file=f"{wd}/{files[k]}")

if __name__ == "__main__":
    name = sys.argv[1]; n = int(sys.argv[2]) if len(sys.argv) > 2 else 10
    wd = os.path.join(B.HERE, "work_tsopt", name); os.makedirs(wd, exist_ok=True)
    def safe(sd):
        try: return one(name, sd, wd)
        except Exception as e: return dict(seed=sd, ok=False, why=repr(e)[:80])
    R = [safe(sd) for sd in range(1, n + 1)]
    json.dump(R, open(f"{wd}/scan2.json", "w"), indent=1)
    good = [r for r in R if r["ok"]]
    for r in R: print(name, r["seed"], r["ok"], r.get("why", ""), r.get("k"), round((r.get("E0", 0) - min([q["E0"] for q in good] or [0])) * 2625.5, 1) if "E0" in r else "", r.get("barrier_kJ"), r.get("guess"), r.get("endXL"), r.get("prof"), flush=True)
