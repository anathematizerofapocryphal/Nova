"""Partial analysis of the mPE positive control from saved checkpoint ensembles (ck/mPE*/opt_k.xyz.gz).
Intact = every RDKit bond within 1.3x its reference length and no extra heavy-atom bond; then Boltzmann 240 K
contact frequencies and replicate similarity (analyze.freq/sim), lowest-E conformer i/i+6 (helix) contacts."""
import os, sys, gzip, glob, itertools, numpy as np
sys.argv = ["x", "240"]; import analyze as an
import ctrl; fs = ctrl.fs; pp = ctrl.pp
m, bb, _ = fs.build("mPE", "t" * 12); nres = 12
B = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in m.GetBonds()]
def frames(t):
    L = t.split("\n"); n = int(L[0]); return [L[i:i + n + 2] for i in range(0, len(L) - n, n + 2) if L[i].strip()]
def intact(X):
    return all(np.linalg.norm(X[i] - X[j]) < 1.9 for i, j in B)
out = {}
for d in sorted(glob.glob("ck8/mPE_*")):
    r = d[-2:]; lo = []; bad = 0; nb = 0
    for f in sorted(glob.glob(d + "/opt_*.xyz.gz")):
        nb += 1
        for x in frames(gzip.open(f, "rt").read()):
            X = np.array([[float(v) for v in l.split()[1:4]] for l in x[2:]]); e = float(x[1].split()[0])
            if not intact(X): bad += 1; continue
            lo.append([e, fs.contacts(X, bb, nres), 0.0])
    e0 = min(l[0] for l in lo)
    for l in lo: l[0] = (l[0] - e0) * 2625.5
    lo.sort(key=lambda l: l[0]); hel = [c for c in lo[0][1] if c[1] - c[0] == 6]
    out[r] = an.freq(lo)
    print(r, "batches", nb, "conf", len(lo), "broken", bad, "lowest: contacts", len(lo[0][1]), "i/i+6", len(hel),
          "| conf with >=3 i/i+6:", sum(1 for l in lo if sum(1 for c in l[1] if c[1]-c[0]==6) >= 3))
ks = sorted(out); print("replicate similarity:", ["%s-%s %.2f" % (a, b, an.sim(out[a], out[b])) for a, b in itertools.combinations(ks, 2)])
