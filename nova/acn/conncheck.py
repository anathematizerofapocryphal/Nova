"""Does a geometry still have the molecule we asked for?

soft_scan() in ts_opt.py drives atoms along restrained distances (force constants 0.3-1.0, 21 steps) and never
checks connectivity. xTB can migrate a substituent between heavy atoms along the way, and the run then reports a
barrier for a DIFFERENT molecule. C2 hit this on 22 Dec: the HF P-N guess had a methyl moved from N to P.

Usage: python conncheck.py <work_tsopt/name> [...]      -> one line per geometry, PASS/FAIL per file
A TS is only meaningful if (a) the skeleton matches the intended reactant and (b) the only changed contacts are
the ones in the reaction's own form/brk lists.

Reference: barrier.build()'s RDKit bond list for the reaction, NOT r0.xyz. C4 found on 22 Dec that r0.xyz is
unsafe as a reference because separate molecules can overlap in the embedded guess, so a spurious contact there
becomes a false "lost bond" later (its PP3 "lost N2-C11" was one). form/brk are subtracted, so the intended
breaking and forming bonds no longer show as failures.

Also checks the PRODUCT end (p.xtbopt.xyz). C4: its first SS1 guess had a dissociated reactant, and IM2 reaches
no proper xTB product with any of 8 seeds - a reaction whose product end never forms has no meaningful barrier,
and checking only the reactant end hides that. nova/switch2/tsopt/tsrun.py on ws4-switch also retries seeds.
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
        b0, expect, name = None, set(), os.path.basename(wd.rstrip("/"))
        try:                                                  # preferred reference: the intended bond graph
            sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
            import barrier as B
            nu, el, kind, sh = B.REACTIONS[name]
            rmol, _, _, form, brk = B.build(nu, el, kind, sh)
            b0 = {tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))) for b in rmol.GetBonds()}
            expect = {tuple(sorted((i, j))) for i, j, *_ in form} | {tuple(sorted(t)) for t in brk}
            print(f"{wd}: reference = barrier.build({name}), {len(expect)} intended changes")
        except Exception as e:
            print(f"{wd}: build() reference unavailable ({type(e).__name__}); falling back to r0.xyz, "
                  f"which can give false FAILs")
        ref = os.path.join(wd, "r0.xyz")
        if b0 is None:
            if not os.path.exists(ref): print(f"{wd}: no r0.xyz either, cannot check"); continue
            sy0, X0 = read(ref); b0 = heavy(sy0, bonds(sy0, X0))
        sy0, _ = read(ref) if os.path.exists(ref) else (None, None)
        for f in ("r.xtbopt.xyz", "ts_guess.xyz", "ts_conv.xyz", "ts_dft.xyz", "p.xtbopt.xyz"):
            p = os.path.join(wd, f)
            if not os.path.exists(p): continue
            sy, X = read(p)
            if sy0 is not None and sy != sy0: print(f"{wd}/{f}: FAIL atom order/composition changed"); continue
            b = heavy(sy, bonds(sy, X))
            gained, lost = (b - b0) - expect, (b0 - b) - expect     # intended changes are not failures
            def nm(s): return ",".join(f"{sy[i]}{i+1}-{sy[j]}{j+1}" for i, j in sorted(s)) or "none"
            print(f"{wd}/{f}: {'PASS' if not (gained or lost) else 'FAIL'} heavy-atom skeleton"
                  f"  gained {nm(gained)}  lost {nm(lost)}")
