"""Processive local reader (ribosome-like) for a metal-site template, using the computed letter energies.
Written 10 Dec ~00:40 UTC, after release_check showed that whole-template copying never lets go of the product.

Picture.  The template is a chain of metal sites (Cu+ = "S letter", Mg2+ = "O letter").  A reader holds only a short
window of it.  At each step:  (1) the open site i trades its solvent NH3 for a letter monomer (S monomer: thiolate
head; O monomer: carboxylate head), right or wrong, reversibly;  (2) the bound monomer is linked to the growing
product (irreversible, rate k_link);  (3) the reader moves on only once site i-1 has let go of its (now linked)
letter: rate k_rel = that letter's dissociation rate.  Only two sites are ever engaged, so the product's hold on the
template never adds up (contrast: 8 sites x ~50 kJ/mol all at once).

Rates (interchange substitution with solvent as the reference, detailed balance with the computed dG at 1 M):
   k_on(L)  = k_ex * c_L / [NH3]          [NH3] = 35 M (neat liquid near 240 K)
   k_off(L) = k_ex * exp(dG_L / RT)       dG_L = DFT free energy of M(NH3)n + L -> M(NH3)n-1 L + NH3   (readout/)
k_ex = solvent exchange rate of the bare ion.  Only water values are measured (Helm & Merbach, Chem. Rev. 2005);
NH3 exchange on Ni2+/Co2+ in liquid NH3 is within a factor ~3 of their water exchange, so water values are used with
an Arrhenius correction and a +-2 order of magnitude sensitivity band.  dG is taken as T-independent (one-for-one
exchange, dS ~ 0; checked in release_check).

Output: per-letter error, time per step and time per 100-letter protein, for several template-metal pairs, two
temperatures, a range of k_link, and the 'ideal letter' window.  Usage: python processive.py [> processive.out]"""
import json, os, sys
import numpy as np

R = 8.314462618e-3
NH3 = 35.0
HERE = os.path.dirname(os.path.abspath(__file__))
RD = "/home/user/nova/inorganic/readout"

# water exchange: k(298 K) / s^-1, dH‡ / kJ mol^-1.  Mg, Al, Cu2: measured.  Zn, Ca: ultrasonic estimates, dH guessed.
# Cu+: not measurable in water (disproportionates); in MeCN/NH3 it is very labile: 1e8 assumed.
KEX = {"Mg": (6.7e5, 43.0), "Al": (1.29, 84.7), "Zn": (5e7, 20.0), "Ca": (5e8, 15.0), "Cu": (1e8, 20.0),
       "Cu2": (4.4e9, 11.5), "Na": (1e9, 10.0)}


def kex(M, T, shift=0.0):
    k298, dH = KEX[M]
    return k298 * np.exp(-dH / R * (1 / T - 1 / 298.15)) * 10 ** shift


def load_dG():
    # Fallback: recompute from the JSONs exactly as analyze_readout does (1 atm -> 1 M correction cancels for 1:1).
    def G(name):
        fn = os.path.join(RD, name.replace(":", "_") + ".json")
        if not os.path.exists(fn): return None
        j = json.load(open(fn))
        if (j.get("donor_M_dist") or 0) > 3.0: return None   # UNBOUND: ligand left the metal, never a dG
        return j["G"]
    out = {}
    for M in ("Mg", "Al", "Zn", "Cu", "Ca", "Na", "Cu2"):
        for L in ("acetate", "MeS-", "imidazole", "HS-", "H2O", "MeSH", "AcOH"):
            g = [G(f"C:{M}:{L}"), G("L:NH3"), G(f"C:{M}:NH3"), G(f"L:{L}")]
            if None in g: continue
            out[(M, L)] = g[0] + g[1] - g[2] - g[3]
    return out


def site(dG_right, dG_wrong, k_ex, k_link, T, c=0.01):
    """Absorbing Markov chain for one template site. States E (solvent), C (right letter bound), W (wrong bound);
    absorbing LC, LW.  Both monomers at concentration c.  Returns P(wrong), mean time to link."""
    RT = R * T
    on = k_ex * c / NH3
    offC = min(k_ex * np.exp(dG_right / RT), 1e12)
    offW = min(k_ex * np.exp(dG_wrong / RT), 1e12)
    # transient generator Q (E, C, W) and absorption rates
    Q = np.array([[-2 * on, on, on],
                  [offC, -(offC + k_link), 0.0],
                  [offW, 0.0, -(offW + k_link)]])
    Rabs = np.array([[0.0, 0.0], [k_link, 0.0], [0.0, k_link]])
    N = np.linalg.inv(-Q)
    P = N @ Rabs
    tmean = N.sum(axis=1)[0]
    return P[0, 1], tmean


def run(pair, dG, T, k_link, shift=0.0, L=("MeS-", "acetate")):
    """pair = (soft metal reading S, hard metal reading O). Returns per-letter error and mean step time (s)."""
    soft, hard = pair; S, O = L
    res = []
    for M, right, wrong in ((soft, S, O), (hard, O, S)):
        if (M, right) not in dG or (M, wrong) not in dG: return None
        k = kex(M, T, shift)
        perr, tlink = site(dG[(M, right)], dG[(M, wrong)], k, k_link, T)
        k_rel = k * np.exp(dG[(M, right)] / (R * T))        # previous letter (linked, right) lets go
        res.append((perr, tlink + 1 / k_rel, 1 / k_rel))
    perr = np.mean([r[0] for r in res]); tstep = np.mean([r[1] for r in res])
    return perr, tstep, [r[2] for r in res]


def fmt_t(s):
    for u, d in (("yr", 3.156e7), ("d", 86400), ("h", 3600), ("min", 60), ("s", 1)):
        if s >= d: return f"{s/d:.3g} {u}"
    return f"{s:.2g} s"


if __name__ == "__main__":
    dG = load_dG()
    print("dG(NH3 -> L) at 240 K used (kJ/mol):")
    for (M, L), v in sorted(dG.items()): print(f"   {M:4s} {L:9s} {v:7.1f}")
    print()
    pairs = [("Cu", "Mg"), ("Cu", "Al"), ("Zn", "Mg"), ("Zn", "Al"), ("Cu", "Ca"), ("Zn", "Ca")]
    out = {}
    for T in (240.0, 270.0, 300.0):
        print(f"=== T = {T:.0f} K   (10 mM of each letter monomer; protein of 100 letters) ===")
        print(f"{'pair':8s} {'k_link/s-1':>10s} {'err/letter':>11s} {'step':>10s} {'100-mer':>10s}   release S-site / O-site")
        for p in pairs:
            for kl in (1e-6, 1e-3, 1.0, 1e3):
                r = run(p, dG, T, kl)
                if r is None: continue
                e, ts, rel = r
                print(f"{p[0]+'/'+p[1]:8s} {kl:10.0e} {e:11.2e} {fmt_t(ts):>10s} {fmt_t(100*ts):>10s}   "
                      f"{fmt_t(rel[0])} / {fmt_t(rel[1])}")
                out[f"{p[0]}/{p[1]} T{T:.0f} kl{kl:g}"] = dict(err=e, step_s=ts, release_s=rel)
            # sensitivity to k_ex (+-2 decades) at k_link = 1e-3
            lo = run(p, dG, T, 1e-3, -2.0); hi = run(p, dG, T, 1e-3, 2.0)
            if lo: print(f"{'':8s} {'k_ex x1e-2':>10s} {lo[0]:11.2e} {fmt_t(lo[1]):>10s}   |  k_ex x1e2: "
                         f"{hi[0]:.2e} {fmt_t(hi[1])}")
        print()
    # ideal letter window: the right letter must hold the site against 35 M NH3 (occupancy >= 0.9), the wrong one
    # must lose by enough for err <= 1e-4, and release should take <= 1 day with a 'typical' k_ex = 1e6 s-1.
    print("=== Ideal letter window (c = 10 mM, k_ex = 1e6 s-1) ===")
    for T in (240.0, 300.0):
        RT = R * T
        occ = -RT * np.log(9 * NH3 / 0.01)
        rel = RT * np.log(1 / (86400 * 1e6))
        print(f"T {T:.0f} K: dG(right) between {rel:6.1f} (release <= 1 day) and {occ:6.1f} kJ/mol (90% occupied);"
              f"  ddG(wrong-right) >= {RT*np.log(1e4):.1f} kJ/mol for 1e-4 errors")
    json.dump(out, open(os.path.join(HERE, "processive.json"), "w"), indent=1)
    # Tether check (added 00:55): a released letter is still tied to the product, one unit from its old site, so it
    # can rebind at k_ex * EM / [NH3] before the reader moves on (translocation rate k_tr).  Effective release =
    # k_off * k_tr / (k_tr + k_rebind).  EM (effective molarity of the tethered head at its old site) = 0.1 to 1 M.
    print("\n=== Tether rebinding: Cu/Mg, k_link = 1e-3 s-1, 100-mer time ===")
    print(f"{'T/K':>5s} {'EM/M':>6s} " + " ".join(f"{'k_tr='+format(k,'.0e'):>12s}" for k in (1e6, 1e3, 1.0)))
    for T in (240.0, 270.0, 300.0):
        for EM in (0.1, 1.0):
            row = []
            for ktr in (1e6, 1e3, 1.0):
                tot = 0.0
                for M, Lr, Lw in (("Cu", "MeS-", "acetate"), ("Mg", "acetate", "MeS-")):
                    k = kex(M, T); p, tl = site(dG[(M, Lr)], dG[(M, Lw)], k, 1e-3, T)
                    koff = k * np.exp(dG[(M, Lr)] / (R * T)); kre = k * EM / NH3
                    tot += tl + (ktr + kre) / (koff * ktr)
                row.append(fmt_t(100 * tot / 2))
            print(f"{T:5.0f} {EM:6.1f} " + " ".join(f"{x:>12s}" for x in row))
