"""Do the relaxed reference species still have the bonds their SMILES say? Checks every cat_*.json reference and every reactant used by barrier.REACTIONS found in the solvolysis cache.
Usage: python bondaudit.py   (seconds; added 22 Dec after a BN chain anion lost its end amine unnoticed)"""
import sys, os, re, json, glob; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, barrier as B, ts_opt as T
from rdkit import Chem


def check(smi, sy, X):
    X = np.array(X); D = np.linalg.norm(X[:, None] - X[None], axis=-1); n = len(sy); m = Chem.AddHs(Chem.MolFromSmiles(smi)); at = [a.GetSymbol() for a in m.GetAtoms()]
    if at != list(sy): return f"atom order differs ({len(at)} vs {n})"
    want = {tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))) for b in m.GetBonds()}
    got = {(i, j) for i in range(n) for j in range(i + 1, n) if D[i, j] < (1.4 if sy[i] == sy[j] == "H" else 1.25) * (T.RCOV[sy[i]] + T.RCOV[sy[j]]) and not (sy[i] == sy[j] == "H" and n > 2)}
    f = lambda q: [f"{sy[i]}{i}-{sy[j]}{j} {D[i, j]:.2f}" for i, j in sorted(q)]
    return "" if want == got else f"lost {f(want - got)} new {f(got - want)}"


if __name__ == "__main__":
    import analyze
    bad = tot = 0
    for p in sorted(glob.glob(os.path.join(T.OUT, "cat_*.json"))):
        s = json.load(open(p))["smi"]; f = os.path.join(B.HERE, "work_tsopt", os.path.basename(p)[:-5], "c.xtbopt.xyz"); tot += 1
        r = check(s, *B.read_xyz(f)[:2]) if os.path.exists(f) else "no geometry kept"
        if r: bad += 1; print("cat ", s, "->", r)
    for s in sorted({x for v in B.REACTIONS.values() for x in v[:2] if x}):
        d = analyze.load(s)
        if not d or "xyz" not in d: continue
        L = d["xyz"].strip().split("\n")[2:]; tot += 1; r = check(s, [l.split()[0] for l in L], [[float(v) for v in l.split()[1:4]] for l in L])
        if r: bad += 1; print("ref ", s, "->", r)
    print(f"{tot} species checked, {bad} with problems")
