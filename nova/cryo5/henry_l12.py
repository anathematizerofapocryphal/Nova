"""l12 of methane with silyl, fluoro, ether, aromatic and polar liquids from measured solubilities at 298 K, 1 atm (lit_henry.md, IUPAC SDS 27/28).
ln x = -ln fL - [ln(V2/Vs) + 1 - V2/Vs] - V2 [(ds - d2)^2 + 2 l12 ds d2]/RT  (methane as hypothetical liquid, V2 52 cm3/mol, d2 11.6, Prausnitz-Shair).
fL is eliminated with hexane, whose l12 with methane is taken as 0.03 (gerg_l12.py, n-pentane 111 K 0.032). Range: hexane l12 0.00-0.05 and
ds +-0.5 (+-1.0 for the amide)."""
import json, numpy as np
RT = 8.314 * 298.15; V2, d2 = 52.0, 11.6
L = {"hexane": (5.01e-3, 131.6, 14.9, .3), "benzene": (2.05e-3, 89.4, 18.8, .3), "D4 siloxane": (9.40e-3, 312, 14.0, .5), "perfluoroheptane": (8.258e-3, 226, 12.0, .5),
     "THF": (1.94e-3, 81.7, 18.6, .5), "methanol": (8.68e-4, 40.7, 29.6, .5), "N-methylformamide": (4.92e-4, 59.1, 30.1, 1.0)}
comb = lambda V: np.log(V2 / V) + 1 - V2 / V
def l(n, lh, sh=0.0):
    x, V, d, e = L[n]; xh, Vh, dh, _ = L["hexane"]
    lnf = -np.log(xh) - comb(Vh) - V2 * ((dh - d2) ** 2 + 2 * lh * dh * d2) / RT; d = d + sh * e
    return ((-np.log(x) - lnf - comb(V)) * RT / V2 - (d - d2) ** 2) / (2 * d * d2)
out = {}
for n in L:
    v = [l(n, a, b) for a in (0, .05) for b in (-1, 1)]; out[n] = dict(l12=l(n, .03), lo=min(v), hi=max(v)); print(f"{n:20s} l12 {l(n, .03):+.3f}  ({min(v):+.3f} to {max(v):+.3f})")
json.dump(out, open("henry_l12.json", "w"), indent=0)
