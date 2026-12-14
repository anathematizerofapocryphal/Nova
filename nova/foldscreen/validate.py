"""Check every stored global-minimum fold for broken bonds (bond in the intended topology longer than 1.3 x the
sum of covalent radii; dative/metal bonds 1.5 x) and for new bonds (non-bonded heavy atoms closer than
0.85 x). Usage: python validate.py [glob]"""
import json, glob, os, re, sys, importlib
import numpy as np
from rdkit import Chem
PT = Chem.GetPeriodicTable()
bad_total = {}
for f in sorted(glob.glob(sys.argv[1] if len(sys.argv) > 1 else "res/*.json")):
    b = os.path.basename(f)[:-5]
    mm = re.match(r"(.+?)_(acetonitrile|hexane|cs2|ch2cl2|acetone)_L(\d+)_s(\d+)(.*)", b)
    if not mm: continue
    fam, solv, L, seed, tag = mm.groups()
    ions = re.match(r"_(\w+?)(\d)x(\d)(?:x(\d))?", tag)
    os.environ["FS_IONS"] = (f"{ions.group(1)}+{ions.group(2)}:{ions.group(3)}" + (f":{ions.group(4)}" if ions.group(4) else "")) if ions else ""
    import foldscreen as F; F = importlib.reload(F)
    R = json.load(open(f)); nbad = 0; ex = []
    for q, r in R.items():
        m, bb, _ = F.build(fam, q); X = np.array(r["X"])
        rc = [PT.GetRcovalent(a.GetAtomicNum()) for a in m.GetAtoms()]
        broken = []
        for bd in m.GetBonds():
            i, j = bd.GetBeginAtomIdx(), bd.GetEndAtomIdx()
            tol = 1.5 if bd.GetBondType() == Chem.BondType.DATIVE or {m.GetAtomWithIdx(i).GetSymbol(), m.GetAtomWithIdx(j).GetSymbol()} & {"Zn", "Cu"} else 1.3
            if np.linalg.norm(X[i] - X[j]) > tol * (rc[i] + rc[j]):
                broken.append(f"{m.GetAtomWithIdx(i).GetSymbol()}{i}-{m.GetAtomWithIdx(j).GetSymbol()}{j}:{np.linalg.norm(X[i]-X[j]):.2f}")
        heavy = [a.GetIdx() for a in m.GetAtoms() if a.GetAtomicNum() > 1]
        bonded = {tuple(sorted((bd.GetBeginAtomIdx(), bd.GetEndAtomIdx()))) for bd in m.GetBonds()}
        new = [f"{m.GetAtomWithIdx(i).GetSymbol()}{i}-{m.GetAtomWithIdx(j).GetSymbol()}{j}" for k, i in enumerate(heavy) for j in heavy[k + 1:]
               if (i, j) not in bonded and np.linalg.norm(X[i] - X[j]) < 0.85 * (rc[i] + rc[j])]
        if broken or new:
            nbad += 1; ex.append((q, broken[:3], new[:3]))
    bad_total[b] = (nbad, len(R))
    flag = "  <-- BAD" if nbad else ""
    print(f"{b:45s} {nbad}/{len(R)} folds with topology changes{flag}")
    for e in ex[:2]: print("     ", e)
