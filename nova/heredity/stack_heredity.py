"""Simulation 1: heredity capacity of stacking self-templating with complex letters (no pairing).

A letter = a ring of n building blocks (directional sequence; types = rotation classes).
Y stacks on X with energy E(Y|X) = lam * min over rotation/flip of sum_i e[X_i][Y_i] + n*e_bb.
Contact energies e[a][b] = contact-exchange w_AB (kJ/mol) from nonhb/ (GFN2-xTB, ALPB hexane).

Incorporation on an X-topped fibre (k_on cancels; 1 M standard state):
  ring Y binds at rate ~ c_Y; it is buried (kept) with probability b/(b + k_off), k_off/b = exp(E(Y|X)/RT)/c_bur
  -> rate_Y = c_Y / (1 + exp(E(Y|X)/RT)/c_bur),  c_bur = total free ring conc (pessimistic burial speed).
Covers both regimes: strong binding -> no discrimination (everything that lands is buried);
weak binding -> no growth. Net growth of the successor S on X needs c_S > exp(E(S|X)/RT).
Best successor s(X) = argmax rate_Y. Cycles of s = heritable stacking codes (length 1 = homo-fibre).
A cycle is heritable if every step grows and has error eps = 1 - rate_s/sum(rate) < EPS.
Pool: c_tot free rings shared equally by all N types (dynamic covalent library at equilibrium).
"""
import itertools, json, math, os, sys
import numpy as np
KON, T_ADD = 1e9, 100.0   # M^-1 s^-1 (diffusion), s between additions (slow, near-equilibrium growth)

HERE = os.path.dirname(os.path.abspath(__file__))
R = 8.314462618e-3
BLOCKS = {"A": "TCNE", "D": "pyridine", "S": "thiadiazole", "Z": "triazine", "N": "benzene"}


def contact_matrix(mode="alpb_hexane"):
    d = json.load(open(os.path.join(HERE, "..", "nonhb", "nonhb_letters.json")))[mode]["w"]
    keys = list(BLOCKS)
    return keys, np.array([[d[f"{BLOCKS[a]}|{BLOCKS[b]}"] for b in keys] for a in keys])


def necklaces(k, n):
    seen, out = set(), []
    for s in itertools.product(range(k), repeat=n):
        c = min(s[i:] + s[:i] for i in range(n))
        if c not in seen:
            seen.add(c); out.append(c)
    return np.array(out)


def stack_energies(rings, e, lam, e_bb):
    """E[x, y] = energy of ring y stacked on ring x (best registry incl. flipped face)."""
    N, n = rings.shape
    variants = []
    for r in range(n):
        rot = np.roll(rings, -r, axis=1)
        variants += [rot, rot[:, ::-1]]
    E = np.full((N, N), np.inf)
    for V in variants:                      # V[y] = a registry of ring y
        S = np.zeros((N, N))
        for i in range(n):
            S += e[rings[:, i][:, None], V[:, i][None, :]]
        E = np.minimum(E, S)
    return lam * E + n * e_bb


def analyse(n, lam, T, c_tot=0.1, e_bb=0.0, EPS=1e-2, mode="alpb_hexane", keep=False):
    keys, e = contact_matrix(mode)
    rings = necklaces(len(keys), n)
    N = len(rings)
    E = stack_energies(rings, e, lam, e_bb)
    c = c_tot / N
    # near-equilibrium (thermodynamic) selection at the fibre end; binding stronger than the reversibility cap
    # (wrong ring cannot leave before the next addition, t_add) saturates: K_eff = min(K, k_on * t_add)
    Kcap = KON * T_ADD
    rate = c * np.minimum(np.exp(np.clip(-E / (R * T), -700, 700)), Kcap)
    s = rate.argmax(1)
    eps = 1.0 - rate[np.arange(N), s] / rate.sum(1)
    grows = c > np.exp(np.clip(E[np.arange(N), s] / (R * T), -700, 700))
    # cycles of the successor map
    cycles, state = [], np.zeros(N, int)
    for x0 in range(N):
        path, x = [], x0
        while state[x] == 0:
            state[x] = 1; path.append(x); x = s[x]
        if state[x] == 1 and x in path:
            cyc = path[path.index(x):]
            cycles.append(cyc)
        for p in path:
            state[p] = 2
    good = [cy for cy in cycles if all(grows[x] and eps[x] < EPS for x in cy)]
    res = dict(n=n, lam=lam, T=T, N_types=N, n_cycles=len(cycles), heritable=len(good),
               heritable_homo=sum(len(cy) == 1 for cy in good), bits=math.log2(len(good)) if good else 0.0,
               median_eps=float(np.median(eps)), frac_growing=float(grows.mean()),
               examples=[["".join(keys[b] for b in rings[x]) for x in cy] + [f"eps={max(eps[x] for x in cy):.1e}"]
                         for cy in sorted(good, key=lambda cy: max(eps[x] for x in cy))[:5]])
    if keep:
        res["_E"], res["_rings"], res["_eps"], res["_s"] = E, rings, eps, s
    return res


if __name__ == "__main__":
    out = []
    for T in (94, 150, 200, 250, 300):
        for lam in (0.25, 0.5, 1.0):
            for n in (3, 4, 5, 6):
                r = analyse(n, lam, T)
                out.append(r)
                print(f"T={T:3d} lam={lam:4.2f} n={n}  types={r['N_types']:5d} growing={r['frac_growing']:.2f} "
                      f"median_eps={r['median_eps']:.1e} heritable={r['heritable']:4d} (homo {r['heritable_homo']:3d}) "
                      f"bits={r['bits']:.1f}  {r['examples'][:2]}", flush=True)
    json.dump(out, open(os.path.join(HERE, "stack_heredity.json"), "w"), indent=1)
