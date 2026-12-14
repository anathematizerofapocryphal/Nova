"""Information read by the polymer: I(template interior; stereosequence) at temperature T, templates equiprobable,
stereosequence distribution Boltzmann over the 8 dyad strings using the basin-hopping minima."""
import json, sys, numpy as np
def info(fn, T):
    E = json.load(open(fn)); RT = 8.314e-3 * T
    keys = sorted({k.split(':')[0] for k in E}); dys = sorted({k.split(':')[1] for k in E})
    P = np.array([[np.exp(-(E[f"{t}:{d}"] - min(E[f"{t}:{x}"] for x in dys)) / RT) for d in dys] for t in keys])
    P /= P.sum(1, keepdims=True); pd = P.mean(0)
    H = lambda p: -(p[p > 0] * np.log2(p[p > 0])).sum()
    I = H(pd) - np.mean([H(p) for p in P])
    best = {t: dys[int(np.argmax(P[i]))] + f" ({P[i].max():.2f})" for i, t in enumerate(keys)}
    return I, best
for fn in sys.argv[1:]:
    for T in (94, 150, 240):
        I, best = info(fn, T); print(f"{fn} T={T}K: I = {I:.2f} of 2 bits; {best}")
