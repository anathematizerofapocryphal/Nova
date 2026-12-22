"""Does every exchange-scan frame keep its bonding? Compares each frame's bonds with the start complex c0.xyz, leaving out
the two bonds that are meant to change (acid atom - old donor, acid atom - new donor). Writes summary_conncheck.txt."""
import os, glob, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
RC = {"H": .31, "B": .84, "C": .76, "N": .71, "O": .66, "F": .57, "Al": 1.21, "P": 1.07, "S": 1.05, "Cl": 1.02, "Ga": 1.22}
out = []
for wd in sorted(glob.glob(os.path.join(HERE, "exchange", "w_*"))):
    pf = next((p for p in (os.path.join(wd, f) for f in ("idx.json", "profile.json", "profile.json.part")) if os.path.exists(p)), None)
    log = os.path.join(wd, "xtbscan.log"); name = os.path.basename(wd)[2:]
    if not pf or not os.path.exists(log):
        out.append(f"{name:34s} no scan yet"); continue
    I = json.load(open(pf)); s = I["syms"]; n = len(s); skip = {frozenset((I["ia"], I["idp"])), frozenset((I["ia"], I["idn"]))}
    r = np.array([RC[a] for a in s]); lim = r[:, None] + r[None]
    def bonds(X, f):
        d = np.linalg.norm(X[:, None] - X[None], axis=2)
        return {(i, j) for i in range(n) for j in range(i + 1, n) if d[i, j] < f * lim[i, j] and frozenset((i, j)) not in skip}
    rd = lambda ls: np.array([[float(v) for v in l.split()[1:4]] for l in ls])
    ref = rd(open(os.path.join(wd, "c0.xyz")).read().splitlines()[2:2 + n]); b0 = bonds(ref, 1.25)
    L = open(log).read().strip().splitlines(); bad = []; nf = 0
    for k, i in enumerate(range(0, len(L), n + 2)):
        X = rd(L[i + 2:i + 2 + n]); nf += 1
        lost, new = b0 - bonds(X, 1.35), bonds(X, 1.20) - b0      # hysteresis: ignore small stretches
        if lost or new:
            bad.append(f"f{k}: lost {[s[a]+str(a)+'-'+s[b]+str(b) for a, b in lost]} new {[s[a]+str(a)+'-'+s[b]+str(b) for a, b in new]}")
    out.append(f"{name:34s} {nf} frames, {len(b0)} bonds: " + ("OK" if not bad else f"CHANGED in {len(bad)}; " + " | ".join(bad[:3])))
open(os.path.join(HERE, "summary_conncheck.txt"), "w").write("\n".join(out) + "\n"); print("\n".join(out))
