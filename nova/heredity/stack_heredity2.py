"""Simulation 1b: add a steric (shape) channel to the stacking alphabet.

Finding from 1a: with purely attractive chemical contacts (all w_AB < 0) the strongest acceptor-rich rings are
the best successor of almost every ring (promiscuity), so no type is heritable at any T or scaling.
Here each block = (chemistry, shape). Shapes: f flat, b bump (substituent), h hole (no substituent, recessed).
Per-position stacking energy = lam * e_chem * MULT[shape pair] + PEN[shape pair]
  b over b: steric clash +P (no chemical contact)    b over h: interlock, full contact (x1.0) and -0.2P bonus
  f over f: full contact                             f over b / b over f: partial contact x0.5, +0.25P
  h over h: weak contact x0.3                        f over h / h over f: x0.6
Pool, incorporation and heredity criteria as in stack_heredity.py.
"""
import itertools, json, math, os, sys
import numpy as np
KON, T_ADD = 1e9, 100.0   # M^-1 s^-1 (diffusion), s between additions (slow, near-equilibrium growth)
import stack_heredity as S

SH = ["f", "b", "h"]
MULT = {("f", "f"): 1.0, ("b", "b"): 0.0, ("h", "h"): 0.3, ("b", "h"): 1.0, ("h", "b"): 1.0,
        ("f", "b"): 0.5, ("b", "f"): 0.5, ("f", "h"): 0.6, ("h", "f"): 0.6}
PENF = {("b", "b"): 1.0, ("b", "h"): -0.2, ("h", "b"): -0.2, ("f", "b"): 0.25, ("b", "f"): 0.25}


def block_matrix(chem, shapes, lam, P):
    keys, e = S.contact_matrix()
    ci = [keys.index(c) for c in chem]
    blocks = [(c, s) for c in chem for s in shapes]
    M = np.zeros((len(blocks), len(blocks)))
    for i, (c1, s1) in enumerate(blocks):
        for j, (c2, s2) in enumerate(blocks):
            M[i, j] = lam * e[keys.index(c1), keys.index(c2)] * MULT[(s1, s2)] + P * PENF.get((s1, s2), 0.0)
    return [c + s for c, s in blocks], M


def analyse(chem, shapes, n, lam, P, T, c_tot=0.1, EPS=1e-2):
    names, M = block_matrix(chem, shapes, lam, P)
    rings = S.necklaces(len(names), n)
    N = len(rings)
    E = S.stack_energies(rings, M, 1.0, 0.0)
    c = c_tot / N
    # near-equilibrium (thermodynamic) selection at the fibre end; binding stronger than the reversibility cap
    # (wrong ring cannot leave before the next addition, t_add) saturates: K_eff = min(K, k_on * t_add)
    Kcap = S.KON * S.T_ADD
    rate = c * np.minimum(np.exp(np.clip(-E / (S.R * T), -700, 700)), Kcap)
    s = rate.argmax(1)
    eps = 1.0 - rate[np.arange(N), s] / rate.sum(1)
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
    nm = lambda x: "-".join(names[b] for b in rings[x])
    return dict(chem="".join(chem), shapes="".join(shapes), n=n, lam=lam, P=P, T=T, N_types=N, heritable=len(good),
                homo=sum(len(cy) == 1 for cy in good), bits=math.log2(len(good)) if good else 0.0,
                min_eps=float(eps.min()), frac_grow=float(grows.mean()),
                examples=[[nm(x) for x in cy] + [f"eps={max(eps[x] for x in cy):.1e}"]
                          for cy in sorted(good, key=lambda cy: max(eps[x] for x in cy))[:4]])


if __name__ == "__main__":
    out = []
    configs = [(list("ADSZN"), ["f"], 4), (list("DSZN"), ["f"], 4), (list("ADSZN"), SH, 3),
               (list("DSZN"), SH, 3), (list("SZN"), SH, 4), (list("DN"), SH, 4)]
    for chem, shapes, n in configs:
        for T in (150, 200, 250, 300):
            best = None
            for lam in (0.1, 0.2, 0.35, 0.5, 0.75, 1.0):
                for P in (0, 10, 20, 40, 80):
                    r = analyse(chem, shapes, n, lam, P, T)
                    out.append(r)
                    if best is None or r["heritable"] > best["heritable"] or (r["heritable"] == best["heritable"] and r["min_eps"] < best["min_eps"]):
                        best = r
            print(f"{''.join(chem):5s} shapes={''.join(shapes):3s} n={n} T={T}: N={best['N_types']} best heritable={best['heritable']} "
                  f"(homo {best['homo']}) bits={best['bits']:.1f} at lam={best['lam']} P={best['P']} min_eps={best['min_eps']:.1e} "
                  f"ex={best['examples'][:2]}", flush=True)
    json.dump(out, open("stack_heredity2.json", "w"))
