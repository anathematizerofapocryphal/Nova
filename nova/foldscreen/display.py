"""What does each folded sequence PRESENT? (user question: does the fold matter if the functional groups differ?)
For every stored global-minimum structure, locate the functional atom of each letter
  a: isobutyl CH (apolar lining), p: nitrile N, b: imidazole N (no H), s: thiol S
and count
  pairs   : functional atoms of different residues within 5 A
  sites   : triples of POLAR letters (p, b, s) on 3 different residues, all pairwise within 6.5 A
            (a possible multi-group active site)
  sig     : site signature = letter types + pairwise distances binned to 1 A; family diversity = number of
            distinct signatures over all sequences (the repertoire of site geometries the family can display)
All linear families use the SAME random sequences (seed 0), so families are compared on identical letter sets.
Usage: python display.py [glob]"""
import json, glob, os, re, sys, itertools
import numpy as np
from rdkit import Chem
import importlib


def hv(a):
    return sum(n.GetAtomicNum() > 1 for n in a.GetNeighbors())


def func_atoms(m, bb, seq):
    D = Chem.GetDistanceMatrix(m)
    bbidx = [i for _, i in bb]; res_of = {i: r for r, i in bb}
    order = sorted(set(r for r, _ in bb)); rank = {r: k for k, r in enumerate(order)}
    out = []
    for a in m.GetAtoms():
        z, i = a.GetSymbol(), a.GetIdx()
        if i in res_of: continue
        kind = None
        if z == "N" and hv(a) == 1 and a.GetTotalNumHs(includeNeighbors=True) == 0: kind = "p"
        elif z == "N" and a.GetIsAromatic() and a.GetTotalNumHs(includeNeighbors=True) == 0: kind = "b"
        elif z == "S" and a.GetTotalNumHs(includeNeighbors=True) == 1: kind = "s"
        elif z == "C" and hv(a) == 3 and sum(n.GetSymbol() == "C" and hv(n) == 1 for n in a.GetNeighbors()) == 2 \
                and a.GetTotalNumHs(includeNeighbors=True) == 1: kind = "a"
        if kind is None: continue
        j = min(bbidx, key=lambda b: D[i, b])
        r = rank[res_of[j]]
        if r < len(seq) and seq[r] == kind: out.append((r, kind, i))
    return out


def analyse(fam, seq, X):
    m, bb, _ = F.build(fam, seq); X = np.asarray(X)
    fa = func_atoms(m, bb, seq)
    pairs = [(k1, k2, np.linalg.norm(X[i1] - X[i2])) for (r1, k1, i1), (r2, k2, i2) in itertools.combinations(fa, 2) if r1 != r2]
    close = [p for p in pairs if p[2] < 5.0]
    pol = [f for f in fa if f[1] in "pbs"]
    sites, sigs = 0, set()
    for t in itertools.combinations(pol, 3):
        if len({f[0] for f in t}) < 3: continue
        d = [np.linalg.norm(X[a[2]] - X[b[2]]) for a, b in itertools.combinations(t, 2)]
        if max(d) < 6.5:
            sites += 1
            sigs.add("".join(sorted(f[1] for f in t)) + ":" + ",".join(str(int(round(x))) for x in sorted(d)))
    return dict(n_func=len(fa), close_pairs=len(close), polar_close=sum(1 for p in close if "a" not in p[:2]), sites=sites, sigs=sigs)


def main():
    global F
    rows = []
    for f in sorted(glob.glob(sys.argv[1] if len(sys.argv) > 1 else "res/*.json")):
        b = os.path.basename(f)[:-5]
        mm = re.match(r"(.+?)_(acetonitrile|hexane|cs2|ch2cl2|acetone)_L(\d+)_s(\d+)(.*)", b)
        if not mm: continue
        fam, solv, L, seed, tag = mm.groups()
        if fam.startswith("coord") or "_r" in tag: continue
        ions = re.match(r"_(\w+?)(\d)x(\d)(?:x(\d))?", tag)
        os.environ["FS_IONS"] = f"{ions.group(1)}+{ions.group(2)}:{ions.group(3)}" + (f":{ions.group(4)}" if ions.group(4) else "") if ions else ""
        import foldscreen as F; F = importlib.reload(F)
        R = json.load(open(f)); per = []; allsig = set()
        for q, r in R.items():
            try: a = analyse(fam, q, r["X"])
            except Exception as ex: print(fam, q, "ERR", ex); continue
            per.append(a); allsig |= a["sigs"]
        if not per: continue
        rows.append((fam, solv, tag or "-", len(per), np.mean([p["close_pairs"] for p in per]), np.mean([p["polar_close"] for p in per]),
                     np.mean([p["sites"] for p in per]), len(allsig), np.mean([r["gap_kJ"] or 0 for r in R.values()])))
    rows.sort(key=lambda r: -r[7])
    print(f"{'family':22s} {'solvent':12s} {'tag':9s} n  pairs<5A polar<5A sites/seq  distinct-site-geometries  mean gap")
    for r in rows:
        print(f"{r[0]:22s} {r[1]:12s} {r[2]:9s} {r[3]}  {r[4]:7.1f}  {r[5]:7.1f}  {r[6]:8.1f}  {r[7]:12d}  {r[8]:14.1f}")


if __name__ == "__main__":
    main()
