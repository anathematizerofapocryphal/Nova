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
    return res


if __name__ == "__main__":
    pr = progress()
    print("PCM progress: " + ", ".join(f"{k} {a}/{b}" for k, (a, b) in pr.items()))
    res = table()
    sv = list(SOLVENTS)
    print(f"{'linkage':28s}" + "".join(f"{s:>8s}" for s in sv))
    for l, row in res.items():
        print(f"{l:28s}" + "".join(f"{row[s]:8.0f}" if s in row else f"{'.':>8s}" for s in sv))
    json.dump(res, open("solvolysis.json", "w"), indent=1)
