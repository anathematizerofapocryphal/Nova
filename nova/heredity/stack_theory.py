"""Simulation 1c: which contact-matrix structures allow whole-face stacking heredity (no pairing assumed)?

Finding from 1a/1b: the real xTB contact matrix (sigma-hole / charge-transfer / aromatic blocks) has a large
'stickiness' component (one block, TCNE-like, binds everything) -> universal binders -> no heritable types.
Synthetic k-block matrices, energies in kJ/mol (contact exchange vs solvent):
  self : like-likes-like (segregation, homochirality, antiparallel dipoles): e_aa = -(e0+D), e_ab = -e0
  pair : complementary permutation (a<->a'), e_a,pi(a) = -(e0+D), others -e0
  + stickiness: e_ab += -sig*(z_a+z_b)/2, z ~ N(0,1) (fixed seed)
For each (structure, k, n, D, sig, T) scan e0 and report the max number of heritable cycles (eps<EPS, growing).
"""
import json, math, sys
import numpy as np
import stack_heredity as S


def matrix(kind, k, e0, D, sig, seed=1):
    e = np.full((k, k), -e0, float)
    perm = [(i ^ 1) if (i ^ 1) < k else i for i in range(k)]
    for a in range(k):
        e[a, a if kind == "self" else perm[a]] -= D
    if sig:
        z = np.random.default_rng(seed).normal(size=k)
        e -= sig * (z[:, None] + z[None, :]) / 2
    return e


def heritable(e, n, T, c_tot=0.1, EPS=1e-2):
    rings = S.necklaces(len(e), n); N = len(rings)
    E = S.stack_energies(rings, e, 1.0, 0.0)
    c = c_tot / N
    rate = c * np.minimum(np.exp(np.clip(-E / (S.R * T), -700, 700)), S.KON * S.T_ADD)
    s = rate.argmax(1); eps = 1 - rate[np.arange(N), s] / rate.sum(1)
    grows = c > np.exp(np.clip(E[np.arange(N), s] / (S.R * T), -700, 700))
    cycles, state = [], np.zeros(N, int)
    for x0 in range(N):
        path, x = [], x0
        while state[x] == 0:
            state[x] = 1; path.append(x); x = s[x]
        if state[x] == 1 and x in path:
            cycles.append(path[path.index(x):])
        for p in path:
            state[p] = 2
    good = [cy for cy in cycles if all(grows[x] and eps[x] < EPS for x in cy)]
    return len(good), N, float(eps.min())


if __name__ == "__main__":
    T = float(sys.argv[1]) if len(sys.argv) > 1 else 200.0
    out = []
    for kind in ("self", "pair"):
        for k in (2, 3, 4):
            for n in (3, 4, 5, 6):
                for sig in (0.0, 2.0, 5.0, 10.0):
                    row = []
                    for D in (2, 4, 6, 8, 12, 16):
                        best = (0, 0, 1.0, None)
                        for e0 in (0, 2, 4, 6, 8, 12):
                            h, N, me = heritable(matrix(kind, k, e0, D, sig), n, T)
                            if h > best[0] or (h == best[0] and me < best[2]):
                                best = (h, N, me, e0)
                        row.append(best[0]); out.append(dict(kind=kind, k=k, n=n, sig=sig, D=D, T=T, heritable=best[0], N=best[1], e0=best[3]))
                    print(f"T={T:.0f} {kind:4s} k={k} n={n} sig={sig:4.1f}  N={best[1]:4d}  heritable for D=2,4,6,8,12,16: {row}", flush=True)
    json.dump(out, open(f"stack_theory_T{int(T)}.json", "w"))
