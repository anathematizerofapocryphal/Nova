"""Titan test: can purely apolar/weakly polar 'letters' tell each other apart in liquid ethane/methane at 94 K?

For every pair of candidate letters (and each letter with the solvent, ethane) find the best contact geometry:
  12 random relative orientations at contact distance -> GFN2-xTB --opt (gas, and ALPB hexane as an apolar-liquid
  stand-in), keep the lowest.  E_int = E(AB) - E(A) - E(B).
Then:
  contact exchange  w_AB = E_AB + E_SS - E_AS - E_BS   (A.S + B.S -> A.B + S.S; S = ethane)
  discrimination    for each letter A: gap between its best partner and its runner-up, in kJ/mol
  error at 94 K     exp(-gap/RT)
Ignores entropy and the multiple-solvent-contacts problem (big letters touch several ethanes). Screening only.
Per-task results saved to data/<A>__<B>__<mode>.json.  Usage: python shape_letters.py [workers]
"""
import json, os, re, subprocess, sys, itertools, math, zlib
import numpy as np
from concurrent.futures import ProcessPoolExecutor, as_completed
from rdkit import Chem
from rdkit.Chem import AllChem

XTB = "/tmp/claude-0/s/494505667444/scratchpad/tools/xtb-dist/bin/xtb"
HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(HERE, "data"); os.makedirs(D, exist_ok=True)
W = os.path.join(HERE, "work"); os.makedirs(W, exist_ok=True)
# Recognition without H-bonds: sigma-hole (chalcogen, halogen, pnictogen), pi-acid/pi-base (quadrupole,
# charge transfer), Lewis base lone pairs, SO2 (S pi-hole). No N-H/O-H donors anywhere.
LET = {"thiadiazole": "c1cnsn1", "BrCN": "BrC#N", "PCl3": "ClP(Cl)Cl", "TCNE": "N#CC(C#N)=C(C#N)C#N",
       "triazine": "c1ncncn1", "benzene": "c1ccccc1", "thiophene": "c1ccsc1", "NMe3": "CN(C)C",
       "pyridine": "c1ccncc1", "C6F6": "Fc1c(F)c(F)c(F)c(F)c1F", "SO2": "O=S=O", "ethane": "CC"}
MODES = {"alpb_hexane": ["--alpb", "hexane"], "alpb_cs2": ["--alpb", "cs2"]}
NSTART = 10
H2KJ = 2625.4996


def env():
    return dict(os.environ, OMP_NUM_THREADS="1", OMP_STACKSIZE="1G")


def xyz_of(smi, seed=7):
    m = Chem.AddHs(Chem.MolFromSmiles(smi)); AllChem.EmbedMolecule(m, randomSeed=seed); AllChem.MMFFOptimizeMolecule(m)
    c = m.GetConformer()
    return [a.GetSymbol() for a in m.GetAtoms()], np.array([list(c.GetAtomPosition(i)) for i in range(m.GetNumAtoms())])


def run_opt(sym, X, wd, tag, extra):
    f = os.path.join(wd, tag + ".xyz")
    with open(f, "w") as o:
        o.write(f"{len(sym)}\n\n" + "\n".join(f"{s} {x:.5f} {y:.5f} {z:.5f}" for s, (x, y, z) in zip(sym, X)) + "\n")
    r = subprocess.run(["bash", "-c", f"ulimit -s unlimited; {XTB} {tag}.xyz --opt loose --namespace {tag} " + " ".join(extra)],
                       cwd=wd, capture_output=True, text=True, env=env())
    e = re.findall(r"TOTAL ENERGY\s+(-?\d+\.\d+)", r.stdout)
    return float(e[-1]) if e else None


def rand_rot(rng):
    q = rng.normal(size=4); q /= np.linalg.norm(q); a, b, c, d = q
    return np.array([[a*a+b*b-c*c-d*d, 2*(b*c-a*d), 2*(b*d+a*c)], [2*(b*c+a*d), a*a-b*b+c*c-d*d, 2*(c*d-a*b)],
                     [2*(b*d-a*c), 2*(c*d+a*b), a*a-b*b-c*c+d*d]])


def monomer(name, mode):
    out = os.path.join(D, f"{name}__{mode}.json")
    if os.path.exists(out):
        return json.load(open(out))["E"]
    wd = os.path.join(W, f"{name}_{mode}"); os.makedirs(wd, exist_ok=True)
    sym, X = xyz_of(LET[name])
    E = run_opt(sym, X, wd, "m", MODES[mode])
    json.dump({"E": E}, open(out, "w"))
    return E


def pair(a, b, mode):
    out = os.path.join(D, f"{a}__{b}__{mode}.json")
    if os.path.exists(out):
        return f"{a}+{b} {mode} cached"
    wd = os.path.join(W, f"{a}_{b}_{mode}"); os.makedirs(wd, exist_ok=True)
    sa, Xa = xyz_of(LET[a]); sb, Xb = xyz_of(LET[b], seed=11)
    Xa -= Xa.mean(0); Xb -= Xb.mean(0)
    ra = np.linalg.norm(Xa, axis=1).max(); rb = np.linalg.norm(Xb, axis=1).max()
    rng = np.random.default_rng(zlib.crc32(f'{a}|{b}'.encode()))
    best = None
    for k in range(NSTART):
        R = rand_rot(rng); u = rng.normal(size=3); u /= np.linalg.norm(u)
        Y = Xb @ R.T
        # slide B in along u until the closest heavy-atom/H contact is ~2.6 A
        for d in np.arange(ra + rb + 3.0, 1.0, -0.1):
            if np.min(np.linalg.norm(Xa[:, None, :] - (Y + d * u)[None, :, :], axis=2)) < 2.6:
                d += 0.1; break
        E = run_opt(sa + sb, np.vstack([Xa, Y + d * u]), wd, f"c{k}", MODES[mode])
        if E is not None and (best is None or E < best):
            best = E
    Eint = (best - monomer(a, mode) - monomer(b, mode)) * H2KJ
    json.dump({"a": a, "b": b, "mode": mode, "E": best, "Eint_kJ": Eint}, open(out, "w"))
    return f"{a}+{b} {mode} Eint={Eint:.1f} kJ/mol"


def analyse():
    R, T = 8.314462618e-3, float(os.environ.get('TLET', '200'))
    names = [n for n in LET if n != "ethane"]
    res = {}
    for mode in MODES:
        E = {}
        for f in os.listdir(D):
            d = json.load(open(os.path.join(D, f)))
            if "Eint_kJ" in d and d["mode"] == mode:
                E[(d["a"], d["b"])] = E[(d["b"], d["a"])] = d["Eint_kJ"]
        if ("ethane", "ethane") not in E:
            continue
        w = {}
        for a, b in itertools.combinations_with_replacement(names, 2):
            if all(k in E for k in [(a, b), (a, "ethane"), (b, "ethane")]):
                w[(a, b)] = w[(b, a)] = E[(a, b)] + E[("ethane", "ethane")] - E[(a, "ethane")] - E[(b, "ethane")]
        print(f"\n{mode}: contact-exchange w_AB (kJ/mol; negative = A-B contact preferred over contacts with ethane)")
        print(" " * 15 + "".join(f"{n[:9]:>10s}" for n in names))
        for a in names:
            print(f"{a:15s}" + "".join(f"{w[(a, b)]:10.1f}" if (a, b) in w else f"{'.':>10s}" for b in names))
        disc = {}
        for a in names:
            row = sorted((w[(a, b)], b) for b in names if (a, b) in w)
            if len(row) >= 2:
                gap = row[1][0] - row[0][0]
                disc[a] = dict(best=row[0][1], w_best=row[0][0], runner=row[1][1], gap=gap, err=math.exp(-gap / (R * T)))
                print(f"  {a:15s} best partner {row[0][1]:15s} ({row[0][0]:+.1f}); runner-up {row[1][1]} gap {gap:.1f} kJ/mol -> error {disc[a]['err']:.1e} at {T:.0f} K")
        res[mode] = {"w": {f"{a}|{b}": v for (a, b), v in w.items()}, "disc": disc}
    json.dump(res, open(os.path.join(HERE, "nonhb_letters.json"), "w"), indent=1)


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "analyse":
        analyse(); sys.exit()
    nw = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    for m in MODES:  # monomers first, serially, so workers don't race on them
        for n in LET:
            monomer(n, m)
    jobs = [(a, b, m) for m in MODES for a, b in itertools.combinations_with_replacement(LET, 2)]
    with ProcessPoolExecutor(nw) as ex:
        for f in as_completed([ex.submit(pair, *j) for j in jobs]):
            print(f.result(), flush=True)
    analyse()
    print("ALLDONE", flush=True)
