"""Solvolysis free energies  linkage + H-Z(neat solvent) -> products (1 M), kJ/mol.
G(solute) = E[B3LYP-D3BJ/def2-TZVP] + G_RRHO[GFN2](T) + dG_PCM[B3LYP/def2-SVP] + RT ln(RT/P0)
G(solvent) = E + G_RRHO(T) + RT ln(Pvap/1 bar)       (pure liquid, activity 1)
Neutral species only: acid/base ionisation of products is NOT included.
"""
import json, math, os, sys
from reactions import SOLVENTS, reactions
from run import load
from dftqueue import gas_path, pcm_path, pcm_tasks

H2KJ = 2625.4996
R = 8.314462618e-3


def tkey(T):
    return f"{T:.2f}"


def _gas(smi):
    p = gas_path(smi)
    return json.load(open(p)) if os.path.exists(p) else None


def G_solute(smi, s):
    g, p = _gas(smi), pcm_path(smi, s)
    if g is None or not os.path.exists(p):
        return None
    T = SOLVENTS[s][1]
    dG = json.load(open(p))["dG"]
    e = (g["E_gas"] + g["E_d3"] + load(smi)["G_rrho"][tkey(T)] + dG) * H2KJ
    return e + R * T * math.log(0.0831446 * T)


def G_solvent(s):
    hz, T, eps, pv, z = SOLVENTS[s]
    g = _gas(hz)
    if g is None:
        return None
    return (g["E_gas"] + g["E_d3"] + load(hz)["G_rrho"][tkey(T)]) * H2KJ + R * T * math.log(pv)


# (1) Leaving-group protonation in superacid media, NOT computed:  dG_prot = 2.303RT(H0 - pK_BH+), +-1 pK unit.
# H0: 100% H2SO4 -12.0, anhydrous HF -15.1.  pK_BH+ (aqueous / H0 scale):
#   CH3NH2  10.64  (CRC Handbook of Chemistry and Physics, dissociation constants of organic bases)
#   CH3OH   -2.05  (Perdoncin & Scorrano, J. Am. Chem. Soc. 1977, 99, 6983)
#   Me3P=NH >=12   (no aqueous value; P1 phosphazene/iminophosphorane bases are pKa(MeCN) ~ 24-27,
#                   Schwesinger et al., Liebigs Ann. 1996, 1055 -> fully protonated; treated as a lower bound)
H0 = {"H2SO4": -12.0, "HF": -15.1}
PKBH = {"CN": 10.64, "CO": -2.05, "CP(C)(C)=N": 12.0}


def lg_prot(s, ps):
    """dG for protonating the leaving group (last product) in s, or None."""
    if s not in H0 or ps[-1] not in PKBH:
        return None
    return 2.303 * R * SOLVENTS[s][1] * (H0[s] - PKBH[ps[-1]])


def progress():
    tot, done = {}, {}
    for m, s in pcm_tasks():
        tot[s] = tot.get(s, 0) + 1
        done[s] = done.get(s, 0) + os.path.exists(pcm_path(m, s))
    return {s: (done[s], tot[s]) for s in tot}


def table():
    res = {}
    for lname, s, rs, ps in reactions():
        gs = [G_solute(x, s) for x in rs + ps]
        gsv = G_solvent(s)
        if None in gs or gsv is None:
            continue
        dG = sum(gs[len(rs):]) - sum(gs[:len(rs)]) - (gsv if len(ps) >= 1 else 0)
        res.setdefault(lname, {})[s] = dG
        p = lg_prot(s, ps)
        if p is not None:
            res[lname][s + "+H+"] = dG + p      # error +-2.303RT (one pK unit) = +-5.2..5.7 kJ/mol
    return res


if __name__ == "__main__":
    pr = progress()
    print("PCM progress: " + ", ".join(f"{k} {a}/{b}" for k, (a, b) in pr.items()))
    res = table()
    sv = ["H2SO4", "H2SO4+H+", "HF", "HF+H+"] + [x for x in SOLVENTS if x not in H0]
    print(f"{'linkage':40s}" + "".join(f"{s:>9s}" for s in sv))
    for l, row in res.items():
        print(f"{l[:40]:40s}" + "".join(f"{row[s]:9.0f}" if s in row else f"{'.':>9s}" for s in sv))
    # Review 14 Dec item 5: thermodynamics only. dG > +40 kJ/mol = safe (equilibrium <1e-7 even at 298 K);
    # 0..+40 = marginal (mass action and errors matter); < 0 = downhill, survival depends on the barrier (not "fast").
    verdict = {l: {s: ("safe" if v > 40 else "marginal" if v >= 0 else "downhill: kinetics decide")
                   for s, v in row.items()} for l, row in res.items()}
    json.dump({"dG": res, "verdict": verdict}, open("solv2.json", "w"), indent=1)
