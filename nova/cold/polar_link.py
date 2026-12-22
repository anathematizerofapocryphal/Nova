"""How polar does a dative link make a chain, and how strongly do links stick to each other in an apolar liquid?
1. GFN2 dipoles of all adducts. delta_p = 37.4 mu / sqrt(V) (Hansen-Beerbower, D and cm3/mol; V = 1.784 V_vdW, container 5's fit).
2. Volume of chain needed per link so that chi < 0.5: chi = V1[a*dp^2 + 2 l12 d1^2]/RT, with the apolar part matched to the solvent (best case),
   a = 0.25 (Hansen weight) or 1, l12 = 0 or 0.02.
3. Pair energies (GFN2 + ALPB hexane, best of 10 random starts) of adducts against all-carbon twins of the same shape.
Writes summary_polar.txt."""
import os, re, json, math, subprocess, tempfile, sys, numpy as np
from rdkit import Chem; from rdkit.Chem import AllChem
import dative_window as W, val_mp2 as V, dative_bulky as DB
XTB = W.Dv.XTB; H = 2625.4996; out = open("summary_polar.txt", "w"); rng = np.random.default_rng(1)
def say(*x): print(*x, flush=True); print(*x, file=out, flush=True)
def xtb(s, X, args):
    with tempfile.TemporaryDirectory() as t:
        open(t + "/m.xyz", "w").write(f"{len(s)}\n\n" + "".join("%s %f %f %f\n" % (a, *x) for a, x in zip(s, X)))
        o = subprocess.run(["bash", "-c", f"ulimit -s unlimited; nice {XTB} m.xyz {args}"], cwd=t, capture_output=True, text=True).stdout; f = t + "/xtbopt.xyz"
        Y = [l.split() for l in open(f).read().split("\n")[2:2 + len(s)]] if os.path.exists(f) else None
    e = re.findall(r"TOTAL ENERGY\s+(-?\d+\.\d+)", o); mu = re.findall(r"full:\s+\S+\s+\S+\s+\S+\s+(\d+\.\d+)", o)
    return float(e[-1]) * H if e else None, float(mu[0]) if mu else None, np.array([[float(v) for v in y[1:4]] for y in Y]) if Y else None
def vol(s, X):
    m = Chem.RWMol(); [m.AddAtom(Chem.Atom(a)) for a in s]; c = Chem.Conformer(len(s)); [c.SetAtomPosition(i, [float(v) for v in x]) for i, x in enumerate(X)]; m.AddConformer(c)
    return 1.784 * 0.6022 * AllChem.ComputeMolVolume(m.GetMol(), gridSpacing=0.15)
def smi(q):
    m = Chem.AddHs(Chem.MolFromSmiles(q)); AllChem.EmbedMolecule(m, randomSeed=7); AllChem.UFFOptimizeMolecule(m); s = [a.GetSymbol() for a in m.GetAtoms()]
    return s, xtb(s, m.GetConformer().GetPositions(), "--opt tight")[2]
D = W.load((DB.OUT,))
say("adduct        mu/D   V cm3/mol  delta_p MPa^0.5 (bare adduct)")
MU = {}
for p in sorted(p for p in D if "-" in p and not p.startswith("26lut-B")):
    a = V.rx(p); s = [q for q, _ in a]; X = np.array([x for _, x in a]); mu = xtb(s, X, "--sp")[1]; v = vol(s, X); MU[p] = mu; say(f"{p:12s} {mu:5.2f}   {v:6.0f}    {37.4 * mu / math.sqrt(v):5.1f}")
say("\nchain volume needed per link, cm3/mol (one CH2 ~ 16.5; one of container 5's shelled units ~ 200)")
for c, T, d1, V1 in (("CH4 94", 94, 14.8, 35.9), ("CH4 111", 111.7, 13.9, 37.9), ("C2H6 184", 184, 15.5, 55.2), ("N2 77", 77, 11.9, 34.7)):
    r = []
    for l in (0, .02):
        for a in (.25, 1):
            q = (0.5 * 8.314 * T / V1 - 2 * l * d1**2) / a; r.append(f"l12={l} a={a}: " + (f"dp<={math.sqrt(q):.1f} V>={(37.4 * 4.5)**2 / q:.0f}" if q > 0 else "none"))
    say(f"  {c:9s} (mu = 4.5 D)  " + " | ".join(r))
T = {"NMe3-BMe3": "C[N+](C)(C)[B-](C)(C)C", "twin tBu-tBu": "CC(C)(C)C(C)(C)C", "PMe3-BMe3": "C[P+](C)(C)[B-](C)(C)C", "quin-BMe3": "C1CC2CC[N+]1(CC2)[B-](C)(C)C", "twin quin": "C1CC2CCC1(CC2)C(C)(C)C",
     "dabco-2BMe3": "C[B-](C)(C)[N+]12CC[N+](CC1)(CC2)[B-](C)(C)C", "twin dabco-2": "CC(C)(C)C12CCC(CC1)(CC2)C(C)(C)C", "SMe2-BMe3": "C[S+](C)[B-](C)(C)C"}
say("\npair          mu/D    E_pair hexane-ALPB kJ/mol (best of 10; second best)")
for n, q in T.items():
    s, X = smi(q); e1, mu, _ = xtb(s, X, "--opt tight --alpb hexane"); X = X - X.mean(0); E = []
    for k in range(10):
        R = np.linalg.qr(rng.normal(size=(3, 3)))[0]; R *= np.sign(np.linalg.det(R)); u = rng.normal(size=3); u /= np.linalg.norm(u); Y = X @ R.T; d = 3.0
        while np.linalg.norm(X[:, None] - (Y + d * u)[None], axis=2).min() < 2.6: d += 0.2
        e = xtb(s * 2, np.vstack([X, Y + d * u]), "--opt --alpb hexane")[0]
        if e: E.append(e - 2 * e1)
    E.sort(); say(f"{n:13s} {mu:5.2f}   {E[0]:6.1f}  ({E[1]:.1f})")
