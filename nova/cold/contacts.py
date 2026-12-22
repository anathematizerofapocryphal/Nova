"""Can dative pairs hold a FOLD (contacts inside one chain) even where they fail as backbone links? Two independent routes, plus limits.
  Kc_bi  = dG_diss(1 M) - (nonpolar solvation lost on pairing, xTB ALPB hexane: Gsasa + Gshift). Two separate molecules.
  Kc_in  = dG_diss + (translation+rotation penalty of pairing at 1 M, ideal gas) - Gsasa loss only. Groups already on one chain.
Route A (chain-entropy bill, main 9.1): n*Kc_in >= 12 residues * T * (15..25 J/mol/K) + RT ln 99
Route B (loop closure): each contact formed often enough that all n are closed 95% of the time: Kc_bi >= RT ln(1 M/EM) + RT ln(p/(1-p)),
        p = 0.95^(1/n), EM = 0.01..1 M. No polypeptide number used.
Ceiling: the contact must let go so the chain can search: tau = ln2/(k_on e^(-Kc_bi/RT)), k_on = 1e10 /M/s, tau <= 1 day (1 yr). Pairs that swap
partners without a barrier (summary_lifetimes) escape the ceiling if a spare base end is near.
Writes summary_contacts.txt."""
import json, math, sys, itertools, numpy as np, val_mp2 as V, dative_window as W, dative_bulky as DB
D = W.load((DB.OUT,)); A = json.load(open("alpb/gsolv.json")); R = W.R; N = 12
C = {"N2_77": 77.0, "CH4_94": 94.0, "CH4_111": 111.7, "C2H6_184": 184.0}
MS = {"H": 1.008, "B": 10.81, "C": 12.011, "N": 14.007, "O": 15.999, "F": 18.998, "Al": 26.982, "P": 30.974, "S": 32.06, "Cl": 35.45, "Ga": 69.723}
_g = {}
def Gtr(n, T):
    """Rigid ideal-gas translation + rotation at 1 M, sigma = 1, kJ/mol."""
    if n not in _g:
        at = V.rx(n); m = np.array([MS[s] for s, _ in at]); X = np.array([x for _, x in at]); X = X - (m @ X) / m.sum()
        I = np.linalg.eigvalsh(np.einsum("i,ijk->jk", m, np.einsum("ij,ij->i", X, X)[:, None, None] * np.eye(3) - np.einsum("ij,ik->ijk", X, X))); _g[n] = m.sum(), I
    M, I = _g[n]; h, k, u = 6.62607015e-34, 1.380649e-23, 1.66053907e-27
    qt = (2 * math.pi * M * u * k * T / h**2) ** 1.5 / (6.02214076e26); qr = math.sqrt(math.pi) * np.prod(np.sqrt(8 * math.pi**2 * I * u * 1e-20 * k * T / h**2))
    return -R * T * math.log(qt * qr)
def split(p):
    b, a = p.split("-", 1); return a, b
pairs = [p for p in D if "-" in p and all(x in D and x in A for x in split(p)) and p in A]
def vals(p, c):
    T = C[c]; a, b = split(p); g = W.dG_diss(D, a, b, c); d = lambda q: A[p][q] - A[a][q] - A[b][q]
    return g, g - d("Gsasa") - d("Gshift"), g + Gtr(p, T) - Gtr(a, T) - Gtr(b, T) - d("Gsasa")
def dg(a, b, c): p = f"{b}-{a}"; return W.dG_diss(D, a, b, c) if p in D else None
out = open("summary_contacts.txt", "w")
def say(*x): print(*x); print(*x, file=out)
say(__doc__); WIN = W.windows()
RES = {}
for c, T in C.items():
    RT = R * T; bill = [N * T * s / 1000 + RT * math.log(99) for s in (15, 25)]; need = lambda n, EM: RT * math.log(1 / EM) + RT * math.log((q := 0.95 ** (1 / n)) / (1 - q))
    top = [RT * math.log(1e10 * t / math.log(2)) for t in (86400., 3.156e7)]
    say(f"\n=== {W.SOLV[c]}: 12-mer bill {bill[0]:.0f}-{bill[1]:.0f}; ceiling {top[0]:.0f} (1 day) / {top[1]:.0f} (1 yr) kJ/mol")
    for n in (2, 3, 4, 6): say(f"   {n} contacts: route A each >= {bill[0]/n:.1f}-{bill[1]/n:.1f};  route B each >= {need(n,1):.1f}-{need(n,.01):.1f}")
    say("   pair          dG_diss  Kc_bi  Kc_in   n=4: A(in)  B(bi)  lets go in 1 day/1 yr")
    L = sorted(((vals(p, c), p) for p in pairs)); RES[c] = {p: v for v, p in L}
    for (g, bi, ins), p in L:
        if bi > top[1] + 6: continue
        ok = lambda v, lo, hi: "yes " if v >= hi else "edge" if v >= lo else "no  "
        say(f"   {p:12s}  {g:6.1f} {bi:6.1f} {ins:6.1f}        {ok(ins, bill[0]/4, bill[1]/4)}     {ok(bi, need(4,1), need(4,.01))}      {'yes' if bi <= top[0] else 'no'}/{'yes' if bi <= top[1] else 'no'}")
say("\n=== Contact + link sets that do not scramble (all four energies known; links = inside the strict window of that solvent)")
say("swap = dG(contact)+dG(link)-dG(crossed pairs); base = dG(contact acid keeps its base over a FREE link base, equal conc.); acid = same for free link acid")
for c in C:
    lo, hi = WIN[c]["floor_slow"], WIN[c]["ceil_perm"]; T = C[c]; RT = R * T; n4 = RT * math.log((q := .95 ** .25) / (1 - q)) + RT * math.log(100); top = RT * math.log(1e10 * 3.156e7 / math.log(2)); hits = []
    for l in pairs:
        al, bl = split(l); gl = dg(al, bl, c)
        if not lo <= gl <= hi: continue
        for k in pairs:
            ac, bc = split(k); g, bi, _ = RES[c][k]
            if ac == al or bc == bl or not n4 <= bi <= top: continue
            x, y = dg(ac, bl, c), dg(al, bc, c)
            if x is None or y is None: continue
            hits.append((g + gl - x - y, l, k, gl, g, g - x, g - y))
    for h in sorted(hits, reverse=True)[:12]: say(f"   {W.SOLV[c]:11s} link {h[1]:11s} {h[3]:5.1f}  contact {h[2]:11s} {h[4]:5.1f}  swap {h[0]:6.1f}  base {h[5]:6.1f}  acid {h[6]:6.1f}")
    if not hits: say(f"   {W.SOLV[c]:11s} none")
