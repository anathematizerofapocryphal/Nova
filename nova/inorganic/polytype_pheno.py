"""Genotype -> phenotype map for polytype genes (SiC-calibrated band model) and selection by stellar spectrum.

Genotype: h/c sequence of period b (a necklace; any binary necklace is a valid close-packed stacking).
Phenotype: conduction-band edge -> optical gap Eg (valence offsets small).
Photochemical fitness (Shockley-Queisser-like): P = sum over photons with E > Eg of (Eg - L), L = 0.8 eV loss,
star = blackbody at T_eff (M 3000, K 4500, G 5800, F 7000 K); photons per unit area at equal bolometric flux.
Outputs: number of distinct phenotypes vs b, neutral-network sizes, the best sequences per star.
"""
import json, itertools
import numpy as np
from polytype_bands import cb_edge_periodic

P = json.load(open("phenotype/band_fit.json")); E0, A, B = P["E0"], P["alpha"], P["beta"]


def necklaces(b):
    seen, out = set(), []
    for t in itertools.product((0, 1), repeat=b):
        rots = [t[i:] + t[:i] for i in range(b)]
        c = min(rots)
        if c in seen: continue
        seen.add(c)
        if any(len(set(rots)) < b and False for _ in [0]): pass
        # skip sequences whose true period is shorter than b (counted at their own b)
        if len(set(rots)) < b: continue
        out.append(c)
    return out


def fitness_table(Egs, Teffs=(3000, 4500, 5800, 7000), L=0.8):
    E = np.linspace(0.3, 6.0, 3000); dE = E[1] - E[0]
    out = {}
    for T in Teffs:
        kT = 8.617e-5 * T
        nph = E**2 / (np.exp(E / kT) - 1)                     # photon number spectrum (arb.)
        nph /= np.sum(nph * E) * dE                            # equal bolometric flux
        cum = np.cumsum(nph[::-1])[::-1] * dE                  # photons above E
        out[T] = np.array([np.interp(g, E, cum) * max(g - L, 0) for g in Egs])
    return out


if __name__ == "__main__":
    res = {}
    allEg, allseq = [], []
    for b in range(1, 15):
        seqs = necklaces(b)
        Egs = [E0 + cb_edge_periodic(np.array(s), A, B, nk=9) for s in seqs]
        allEg += Egs; allseq += ["".join("hc"[1 - x] for x in s) for s in seqs]
        distinct = len(set(np.round(Egs, 2)))
        res[b] = dict(n_genotypes=len(seqs), n_distinct_Eg_10meV=distinct, Eg_min=float(min(Egs)), Eg_max=float(max(Egs)))
        print(f"b={b:2d}: genotypes {len(seqs):5d}  distinct Eg (10 meV bins) {distinct:3d}  range {min(Egs):.2f}-{max(Egs):.2f} eV", flush=True)
    allEg = np.array(allEg)
    F = fitness_table(allEg)
    best = {}
    for T, f in F.items():
        i = np.argsort(-f)[:5]
        top = [(allseq[k], round(float(allEg[k]), 3), round(float(f[k] / f.max()), 3)) for k in i]
        # neutral network: how many genotypes within 1% of the best fitness
        nn = int(np.sum(f > 0.99 * f.max()))
        best[T] = dict(top=top, n_within_1pct=nn, Eg_opt=float(allEg[i[0]]))
        print(f"T_eff {T} K: best Eg {allEg[i[0]]:.2f} eV, {nn} genotypes within 1% of best; top {top[:3]}")
    # bits actually expressed: entropy of Eg (10 meV bins) over all genotypes vs bits stored
    h, _ = np.histogram(allEg, bins=np.arange(2.3, 3.5, 0.01)); p = h[h > 0] / h.sum()
    print(f"stored bits up to b=14: {np.log2(len(allEg)):.1f}; expressed phenotype entropy {-(p*np.log2(p)).sum():.1f} bits")
    json.dump(dict(per_b=res, best=best, stored_bits=float(np.log2(len(allEg))),
                   expressed_bits=float(-(p * np.log2(p)).sum())), open("phenotype/pheno_map.json", "w"), indent=1)
