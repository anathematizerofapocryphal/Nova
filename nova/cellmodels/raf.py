"""A3 autocatalytic closure (RAF) in a polymer model with the nova alphabet.
Molecules: all strings over A letters up to length n. Food: length <= 2. Reactions: reversible ligation a+b <-> ab.
Each molecule of length >= m catalyses each reaction with probability p = f/R (f = mean catalysed reactions per molecule).
RAF found with the Hordijk-Steel reduction. Output: f at which P(RAF) = 0.5, for A = 2 and 4, catalyst min length m.
Usage: python raf.py  -> raf.json"""
import itertools, json, sys, numpy as np
def network(A, n):
    mols = [''.join(s) for l in range(1, n + 1) for s in itertools.product('abcd'[:A], repeat=l)]
    idx = {s: i for i, s in enumerate(mols)}; r1, r2, pr = [], [], []
    for s in mols:
        for k in range(1, len(s)): r1.append(idx[s[:k]]); r2.append(idx[s[k:]]); pr.append(idx[s])
    L = np.array([len(s) for s in mols])
    return np.array(r1), np.array(r2), np.array(pr), L
def closure(on, r1, r2, pr, food):
    c = food.copy()
    while True:
        act = on & ((c[r1] & c[r2]) | c[pr])
        new = c.copy(); new[r1[act]] = True; new[r2[act]] = True; new[pr[act]] = True
        if (new == c).all(): return c
        c = new
def has_raf(net, f, m, rng):
    r1, r2, pr, L = net; R = len(pr); cand = np.where(L >= m)[0]; p = f / R
    ncat = rng.binomial(len(cand), p, size=R); ptr = np.r_[0, np.cumsum(ncat)]
    cats = cand[rng.integers(0, len(cand), size=ptr[-1])]
    food = L <= 2; on = np.ones(R, bool)
    while True:
        c = closure(on, r1, r2, pr, food)
        catd = np.zeros(R, bool)
        if ptr[-1]:
            hit = c[cats]; catd = np.add.reduceat(hit.astype(int), ptr[:-1].clip(max=len(hit) - 1)) > 0
            catd &= ncat > 0
        new = on & catd & ((c[r1] & c[r2]) | c[pr])
        if (new == on).all(): return bool(on.any())
        on = new
def f50(A, n, m, trials=40):
    net = network(A, n); rng = np.random.default_rng(1); lo, hi = 0.05, 8.0
    for _ in range(9):
        mid = (lo * hi) ** 0.5; P = np.mean([has_raf(net, mid, m, rng) for _ in range(trials)])
        lo, hi = (mid, hi) if P < 0.5 else (lo, mid)
    return (lo * hi) ** 0.5, len(net[2]), len(net[3])
if __name__ == "__main__":
    out = []
    for A, ns in ((2, (5, 6, 7, 8)), (4, (3, 4, 5, 6, 7))):
        for n in ns:
            for m in (1, n - 1):
                f, R, N = f50(A, n, m); out.append(dict(A=A, n=n, min_cat_len=m, reactions=R, molecules=N, f50=f, p50=f / R))
                print(out[-1], flush=True); json.dump(out, open("raf.json", "w"), indent=1)
