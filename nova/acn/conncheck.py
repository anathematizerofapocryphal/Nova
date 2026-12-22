"""Does a geometry still have the molecule we asked for?

soft_scan() in ts_opt.py drives atoms along restrained distances (force constants 0.3-1.0, 21 steps) and never
checks connectivity. xTB can migrate a substituent between heavy atoms along the way, and the run then reports a
barrier for a DIFFERENT molecule. C2 hit this on 22 Dec: the HF P-N guess had a methyl moved from N to P.

Usage: python conncheck.py <work_tsopt/name> [...]      -> one line per geometry, PASS/FAIL per file
A TS is only meaningful if (a) the heavy-atom skeleton matches the intended reactant and (b) the only changed
contacts are the ones in the reaction's form/brk lists.
"""
import sys, os, itertools, numpy as np
R = {"H": .31, "B": .84, "C": .76, "N": .71, "O": .66, "F": .57, "Si": 1.11, "P": 1.07, "S": 1.05, "Cl": 1.02}

def read(p):
    L = open(p).read().split("\n"); n = int(L[0].split()[0])
    sy = [l.split()[0] for l in L[2:2 + n]]
    X = np.array([[float(v) for v in l.split()[1:4]] for l in L[2:2 + n]])
    return sy, X

def bonds(sy, X, tol=1.3):
    out = set()
    for i, j in itertools.combinations(range(len(sy)), 2):
        rc = R.get(sy[i], 1.0) + R.get(sy[j], 1.0)
        if np.linalg.norm(X[i] - X[j]) < tol * rc: out.add((i, j))
    return out

def heavy(sy, bs): return {(i, j) for i, j in bs if sy[i] != "H" and sy[j] != "H"}

if __name__ == "__main__":
    for wd in sys.argv[1:]:
        ref = os.path.join(wd, "r0.xyz")                      # the embedded reactant: what we asked for
        if not os.path.exists(ref): print(f"{wd}: no r0.xyz, cannot check"); continue
        sy0, X0 = read(ref); b0 = heavy(sy0, bonds(sy0, X0))
        for f in ("r.xtbopt.xyz", "ts_guess.xyz", "ts_conv.xyz", "ts_dft.xyz"):
            p = os.path.join(wd, f)
            if not os.path.exists(p): continue
            sy, X = read(p)
            if sy != sy0: print(f"{wd}/{f}: FAIL atom order/composition changed"); continue
            b = heavy(sy, bonds(sy, X))
            gained, lost = b - b0, b0 - b
            def nm(s): return ",".join(f"{sy[i]}{i+1}-{sy[j]}{j+1}" for i, j in sorted(s)) or "none"
            print(f"{wd}/{f}: {'PASS' if not (gained or lost) else 'FAIL'} heavy-atom skeleton"
                  f"  gained {nm(gained)}  lost {nm(lost)}")
