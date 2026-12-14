"""Step between storage and protein, part 1: how faithfully does a METAL-ION TEMPLATE choose monomers?
Model (direct templating): the stored sequence is a row of metal sites M_i. At each site one ligand position is
open; it is filled by a monomer letter L (side-group donor: O = carboxylate, S = thiolate, N = imidazole, ...) or
stays with solvent NH3. Equilibrium occupancy from the computed exchange free energies (inorganic/readout,
M06-2X/TZVP + PCM, 1 M standard state, 240 K values used at all T: no temperature correction of dG):
    P(L | M) ~ c_L * exp(-dG(M,L)/RT),   NH3: c = 35 M (neat solvent), dG = 0.
Outputs per metal set and monomer concentration: occupancy matrix, error per letter (probability that the
bound letter is not the intended one, given it is a monomer), empty-site probability, and I(M;L) per site.
'Proofreading': a second, independent binding check (e.g. a temperature-swing release-rebind before the link is
made) multiplies discriminations, error ~ err^2 / (err^2 + (1-err)^2)."""
import json, glob, os, itertools, sys
import numpy as np
RD = "/home/user/nova/inorganic/readout"
R = 8.314462618e-3


def table():
    G = {}
    for f in glob.glob(f"{RD}/*.json"):
        d = json.load(open(f)); n = d["name"]
        if d.get("G") is not None: G[n] = d
    lig = {n.split(":")[1]: v["G"] for n, v in G.items() if n.startswith("L:")}
    dG, flags = {}, {}
    for n, v in G.items():
        if not n.startswith("C:"): continue
        _, M, L = n.split(":")
        if L == "NH3" or f"C:{M}:NH3" not in G or L not in lig: continue
        dG[(M, L)] = (v["G"] + lig["NH3"] - G[f"C:{M}:NH3"]["G"] - lig[L])
        flags[(M, L)] = ("o" if (v.get("donor_M_dist") or 0) > 3.0 else "")
    return dG, flags


def occupancy(dG, metals, letters, c, T):
    P = {}
    for M in metals:
        w = {"NH3": 35.0}
        for L in letters:
            if (M, L) in dG: w[L] = c * np.exp(-dG[(M, L)] / (R * T))
        Z = sum(w.values()); P[M] = {k: v / Z for k, v in w.items()}
    return P


def report(metals, letters, code, c, T, dG):
    P = occupancy(dG, metals, letters, c, T)
    out = []
    for M in metals:
        mono = {L: P[M].get(L, 0.0) for L in letters}; s = sum(mono.values())
        err = 1 - mono[code[M]] / s if s > 0 else 1.0
        out.append((M, code[M], P[M]["NH3"], err))
    # mutual information between template metal (uniform) and bound monomer letter (given a monomer bound)
    pj = np.array([[P[M].get(L, 0) for L in letters] for M in metals]); pj = pj / pj.sum(1, keepdims=True) / len(metals)
    pm = pj.sum(1, keepdims=True); pl = pj.sum(0, keepdims=True)
    I = float(np.nansum(pj * np.log2(pj / (pm * pl))))
    return out, I


if __name__ == "__main__":
    dG, flags = table()
    print("exchange dG (kJ/mol) available:", {f"{k[0]}:{k[1]}": round(v) for k, v in sorted(dG.items())})
    cases = [("Cu/Al reading S/O", ["Cu", "Al"], ["MeS-", "acetate"], {"Cu": "MeS-", "Al": "acetate"}),
             ("Zn/Al reading S/O", ["Zn", "Al"], ["MeS-", "acetate"], {"Zn": "MeS-", "Al": "acetate"}),
             ("Cu/Zn reading S/O", ["Cu", "Zn"], ["MeS-", "acetate"], {"Cu": "MeS-", "Zn": "acetate"}),
             ("Cu/Zn/Al reading S/HS/O", ["Cu", "Zn", "Al"], ["MeS-", "HS-", "acetate"],
              {"Cu": "MeS-", "Zn": "HS-", "Al": "acetate"})]
    res = {}
    for name, metals, letters, code in cases:
        if not all((M, L) in dG for M in metals for L in letters):
            print(f"\n{name}: missing", [f"{M}:{L}" for M in metals for L in letters if (M, L) not in dG]); continue
        print(f"\n== {name}")
        for T in (240.0, 300.0, 330.0):
            for c in (1e-3, 1e-2, 1e-1):
                out, I = report(metals, letters, code, c, T, dG)
                errs = [o[3] for o in out]; e2 = [e * e / (e * e + (1 - e) ** 2) for e in errs]
                print(f" T={T:.0f} c={c:g} M: " + "  ".join(f"{M}->{L}: empty {pe:.2f} err {e:.1e} (2-check {e2_:.1e})"
                      for (M, L, pe, e), e2_ in zip(out, e2)) + f"   I={I:.2f}/{np.log2(len(metals)):.2f} bits")
                res[f"{name}|{T:.0f}|{c:g}"] = dict(errors=errs, errors_2check=e2, empty=[o[2] for o in out], I=I)
    json.dump(dict(dG={f"{k[0]}:{k[1]}": v for k, v in dG.items()}, results=res), open("template_fidelity.json", "w"), indent=1)
