"""Paper test of the 'ligand-field genome' (review 2, proposal A).

Question: can a template node lock (oxidise to an inert state) the MATCHING labile M(II) letter and not the others?
Two selection routes:
 1. Threshold: a node with oxidising potential E_node oxidises every letter with E_letter < E_node.
    Outcome: nested, not one-to-one -> a strong node locks all weaker letters too.
 2. Marcus 'rate matching': k ~ exp(-(lambda + dG)^2 / (4 lambda kT)), dG = -(E_node - E_letter) (one electron, eV).
    In the inverted region (-dG > lambda) the rate falls again, so each node has a best-matched letter.
Error for letter j at node i = k_ij / sum_k k_ik, assuming equal occupancy of labile letters (binding preference
from LFSE/HSAB would multiply in; ignored here).
Potentials (V vs SHE, aqueous, from memory; ligand sets will shift them):
  Cr3+/Cr2+ -0.41, Fe(CN)6 3-/4- +0.36, Co(NH3)6 3+/2+ +0.10, Fe3+/Fe2+ +0.77, Mn3+/Mn2+ +1.51, Co3+/Co2+ +1.82
"""
import math, itertools
kB = 8.617333e-5  # eV/K

def marcus(dG, lam, T):
    return math.exp(-(lam + dG) ** 2 / (4 * lam * kB * T))

def matrix(E_letters, lam, T, offset):
    """nodes are tuned so that node i's best partner is letter i: E_node_i = E_letter_i + lam (optimum -dG = lam)."""
    names = list(E_letters)
    out = {}
    for i in names:
        En = E_letters[i] + lam + offset
        ks = {j: marcus(-(En - E_letters[j]), lam, T) for j in names}
        s = sum(ks.values())
        out[i] = {j: ks[j] / s for j in names}
    return out

if __name__ == "__main__":
    T = 240.0
    print("Route 1, threshold: a node that can oxidise letter X also oxidises every letter with a lower potential.")
    print("  -> one-to-one pairing impossible by thermodynamics alone; at best a 'nested' code.\n")
    print("Route 2, Marcus rate matching. Error of the best-matched node vs letter spacing dE and reorganisation lambda (240 K):")
    print(f"{'lambda (eV)':>11s}" + "".join(f"{f'dE={d:.1f} V':>12s}" for d in (0.2, 0.4, 0.6, 0.8, 1.0)))
    for lam in (0.3, 0.5, 0.8, 1.2):
        row = []
        for d in (0.2, 0.4, 0.6, 0.8, 1.0):
            E = {f"L{k}": k * d for k in range(4)}  # 4 letters evenly spaced
            m = matrix(E, lam, T, 0.0)
            worst = max(1 - m[i][i] for i in m)
            row.append(worst)
        print(f"{lam:11.1f}" + "".join(f"{e:12.1e}" for e in row))
    print("\nReal letters (aqueous potentials, nodes set at E_letter + lambda, lambda = 0.6 eV, 240 K):")
    E = {"Cr(II)": -0.41, "Co(II)am": 0.10, "Fe(II)cn": 0.36, "Fe(II)aq": 0.77, "Mn(II)": 1.51}
    m = matrix(E, 0.6, T, 0.0)
    print(" node\\letter " + "".join(f"{j:>10s}" for j in E))
    for i in E:
        print(f" {i:11s}" + "".join(f"{m[i][j]:10.1e}" for j in E))
    print("\nLability contrast (water-exchange, 298 K, aqueous ions; from memory):")
    k = {"Cr2+": 1e9, "Cr3+": 2.4e-6, "Co2+": 3e6, "Co3+ (ammine)": 1e-6, "Fe2+": 4e6, "Fe3+": 1.6e2, "Mn2+": 2e7}
    for a, b in [("Cr2+", "Cr3+"), ("Co2+", "Co3+ (ammine)"), ("Fe2+", "Fe3+")]:
        print(f"  {a} / {b}: {k[a]/k[b]:.1e} = {math.log(k[a]/k[b]):.1f} RT   (relative rule needs 13.8 RT)")
