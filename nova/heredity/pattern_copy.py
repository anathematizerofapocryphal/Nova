"""Inorganic Simulation I2: can a crystal copy an arbitrary 2D pattern of cations from layer to layer?
(A quantitative test of the Cairns-Smith 'crystal gene' idea, with positional mapping and no letter pairing.)

Lattice: layers of L x L cation sites, two cation types s = +1 (e.g. M3+) / -1 (M2+), composition set by the melt.
Energy (units of RT at the growth temperature; all couplings are effective pair terms, e.g. from bond-valence /
electrostatic balance across shared anions):
  vertical  -Jv * s_i(new) * m(s_i(below))   m = -1: 'complementary' (Pauling: a high-valent cation below prefers a
                                                low-valent one above), m = +1: like-with-like
  in-plane  +Jh * s_i s_j over nearest neighbours (antiferro, cation avoidance; Loewenstein-type)
  melt      -mu * s_i (composition / chemical potential)
Growth: the surface layer equilibrates with the melt (Metropolis sweeps, n_eq) while the layer below is fixed;
then it is buried and frozen (bulk exchange neglected here). Repeat for G layers.
Lattices: 'square' (unfrustrated antiferro) and 'triangular' (frustrated: Wannier residual entropy 0.323 k/site,
i.e. huge ground-state degeneracy the template can choose among without in-plane cost).
Measured: per-site fidelity to the mapping, and mutual information I(layer 0; layer g) in bits/site for g = 1..G
(from paired site statistics), i.e. how much of an arbitrary random pattern survives g copy generations.
"""
import json, math, sys
import numpy as np


def neighbours(L, lattice):
    idx = np.arange(L * L).reshape(L, L)
    nb = [np.roll(idx, 1, 0), np.roll(idx, -1, 0), np.roll(idx, 1, 1), np.roll(idx, -1, 1)]
    if lattice == "triangular":
        nb += [np.roll(np.roll(idx, 1, 0), 1, 1), np.roll(np.roll(idx, -1, 0), -1, 1)]
    return np.stack([n.ravel() for n in nb], 1)


def colouring(L, lattice):
    i, j = np.indices((L, L))
    return ((i + j) % 2 if lattice == "square" else (i - j) % 3).ravel()   # independent sublattices


def grow_layer(below, nb, col, Jv, Jh, mu, mapping, n_eq, rng):
    N = below.size
    s = rng.choice([-1, 1], size=N)
    field = Jv * mapping * below + mu
    for _ in range(n_eq):
        for c in np.unique(col):
            sites = np.where(col == c)[0]
            loc = -Jh * s[nb[sites]].sum(1) + field[sites]      # energy of s_i=+1 relative: -s_i*loc
            dE = 2 * s[sites] * loc                              # flipping s_i -> -s_i costs dE
            acc = (dE <= 0) | (rng.random(sites.size) < np.exp(-np.clip(dE, 0, 50)))
            s[sites[acc]] *= -1
    return s


def mutual_info(a, b):
    p = np.zeros((2, 2))
    for x in (0, 1):
        for y in (0, 1):
            p[x, y] = np.mean(((a > 0) == x) & ((b > 0) == y))
    px, py = p.sum(1), p.sum(0)
    return float(sum(p[x, y] * math.log2(p[x, y] / (px[x] * py[y])) for x in (0, 1) for y in (0, 1) if p[x, y] > 0))


def run(lattice, Jv, Jh, mu=0.0, mapping=-1, L=48, G=20, n_eq=60, seed=0):
    rng = np.random.default_rng(seed)
    nb, col = neighbours(L, lattice), colouring(L, lattice)
    layer0 = rng.choice([-1, 1], size=L * L)        # arbitrary information
    layers, cur = [layer0], layer0
    for g in range(G):
        cur = grow_layer(cur, nb, col, Jv, Jh, mu, mapping, n_eq, rng)
        layers.append(cur)
    target = [layer0 * (mapping ** g) for g in range(G + 1)]
    fid1 = float(np.mean(layers[1] == target[1]))
    mi = [mutual_info(layer0, layers[g]) for g in (1, 2, 5, 10, 20) if g <= G]
    return dict(lattice=lattice, Jv=Jv, Jh=Jh, mu=mu, mapping=mapping, fid1=fid1, MI=mi)


if __name__ == "__main__":
    out = []
    for lattice in ("square", "triangular"):
        for Jh in (0.0, 0.5, 1.0, 2.0, 4.0):
            for Jv in (0.5, 1.0, 2.0, 3.0, 4.0, 6.0):
                r = run(lattice, Jv, Jh)
                out.append(r)
                print(f"{lattice:10s} Jh={Jh:3.1f} Jv={Jv:3.1f} RT: fidelity(1 layer)={r['fid1']:.3f}  "
                      f"MI bits/site after g=1,2,5,10,20: {[round(x, 3) for x in r['MI']]}", flush=True)
    json.dump(out, open("pattern_copy.json", "w"), indent=1)
