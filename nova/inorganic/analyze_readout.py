"""Cation -> ligand 'codon table' from readout/*.json.
dG(M,L) = G[M(NH3)n-1 L] + G[NH3] - G[M(NH3)n] - G[L]   (kJ/mol; 1 M standard states cancel, 2 -> 2 species;
the constant +RT ln 40 for releasing NH3 into neat solvent is omitted: it cancels in every comparison).
Readout: at each site of metal M, ligands compete at equal concentration -> p(L|M) ~ exp(-dG/RT).
I(M;L) with equiprobable metals = bits of the cation pattern transferred to the bound ligand, per site.
Flags: nimag (xTB, usually NH3 rotors), CN changes (ligand chelating or NH3 lost)."""
import json, glob, os, itertools, sys
import numpy as np
D = {}
for f in glob.glob(os.path.join(os.path.dirname(os.path.abspath(__file__)), "readout", "*.json")):
    d = json.load(open(f)); D[d["name"]] = d
METALS = ["Mg", "Al", "Zn", "Cu", "Ca", "Na", "Fe"]
LIGS = ["acetate", "MeS-", "imidazole", "HS-", "MeNH2", "CN-", "Cl-", "H2O"]
CN0 = {"Mg": 6, "Al": 6, "Zn": 4, "Fe": 6, "Cu": 2, "Ca": 6, "Na": 6}
dG = {}
for M in METALS:
    p = D.get(f"C:{M}:NH3")
    for L in LIGS:
        c = D.get(f"C:{M}:{L}")
        if p and c and f"L:{L}" in D and "L:NH3" in D and (c.get("donor_M_dist") or 0) <= 3.0:   # >3 A = UNBOUND, never a dG
            dG[(M, L)] = c["G"] + D["L:NH3"]["G"] - p["G"] - D[f"L:{L}"]["G"]
print("dG(exchange of one NH3 for L), kJ/mol   [* = CN changed, o = ligand not inner-sphere (ion pair), i = imaginary modes]")
print("        " + "".join(f"{L:>10s}" for L in LIGS))
for M in METALS:
    row = f"{M:6s}  "
    for L in LIGS:
        if (M, L) in dG:
            c = D[f"C:{M}:{L}"]; flag = ("o" if (c.get("donor_M_dist") or 0) > 3.0 else ("*" if c["cn_now"] != CN0[M] else " ")) + ("i" if c["nimag"] else " ")
            row += f"{dG[(M, L)]:8.0f}{flag}"
        elif ((D.get(f"C:{M}:{L}") or {}).get("donor_M_dist") or 0) > 3.0:
            row += f"{'UNBOUND':>10s}"
        else:
            row += f"{'-':>10s}"
    print(row)
# double differences vs Mg
if any(k[0] == "Mg" for k in dG):
    print("\nddG = dG(M,L) - dG(Mg,L): negative = L prefers M over Mg")
    for M in METALS[1:]:
        print(f"{M:6s}  " + "".join(f"{dG[(M,L)]-dG[('Mg',L)]:10.0f}" if (M, L) in dG and ('Mg', L) in dG else f"{'-':>10s}" for L in LIGS))
# information per site, for every metal subset that is complete over a common ligand set
for T in (94, 240):
    RT = 8.314e-3 * T
    Ms = [M for M in METALS if all((M, L) in dG for L in LIGS if any((m, L) in dG for m in METALS))]
    Ls = [L for L in LIGS if all((M, L) in dG for M in Ms)]
    if len(Ms) >= 2 and len(Ls) >= 2:
        P = np.array([[np.exp(-(dG[(M, L)] - min(dG[(M, x)] for x in Ls)) / RT) for L in Ls] for M in Ms])
        P /= P.sum(1, keepdims=True); pl = P.mean(0)
        H = lambda p: -(p[p > 0] * np.log2(p[p > 0])).sum()
        I = H(pl) - np.mean([H(p) for p in P])
        print(f"\nT={T} K, metals {Ms}, ligands {Ls}: I = {I:.2f} bits of {np.log2(len(Ms)):.2f};",
              {M: Ls[int(np.argmax(P[i]))] + f"({P[i].max():.2f})" for i, M in enumerate(Ms)})
