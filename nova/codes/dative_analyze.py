"""Analyse dative (Lewis acid-base) letter pairs from dative_data/*.json.

G(species, solvent) = E_tz + E_d3 + G_rrho(T) + dG_pcm(solvent) + RT ln(0.08314 T)   [1 M standard state]
Binding:  dG(A.B) = G(A.B) - G(A) - G(B)                                     (1 M standard state)

Solvent competition (the solvent molecule S is present at its own liquid concentration c_S):
  NH3 liquid: acid sites sit as A.NH3.  A.NH3 + B -> A.B + NH3    dG_eff = dG(A.B) - dG(A.NH3) + RT ln c_NH3
  SO2 liquid: base sites sit as B.SO2.  A + B.SO2 -> A.B + SO2    dG_eff = dG(A.B) - dG(B.SO2) + RT ln c_SO2
  CO2 liquid: same with B.CO2.
  apolar:     nothing competes, dG_eff = dG(A.B)
Only applied when the competing complex is favourable (dG_comp < -RT ln c_S), otherwise the free site dominates.

Gas-phase check against Brown's classic adduct data (1 atm standard state).
"""
import json, os, glob, math

HERE = os.path.dirname(os.path.abspath(__file__))
R = 8.314462618e-3  # kJ/mol/K
HART = 2625.4996
EPS_T = {"apolar": 298.15, "NH3": 240.0, "SO2": 250.0, "CO2": 260.0}
CONC = {"NH3": 40.0, "SO2": 22.8, "CO2": 23.0}       # mol/L of the neat liquid at T
COMPETE = {"NH3": ("acid", "NH3"), "SO2": ("base", "SO2"), "CO2": ("base", "CO2")}
ACIDS = ["BMe3", "AlMe3"]
BASES = ["NMe3", "pyridine", "lutidine", "PMe3", "MeCN", "NH3", "Me2O"]
# Brown et al.: gas-phase dH (kcal/mol); dG(298, 1 atm) where known
EXP = {"BMe3.NMe3": dict(dH=-17.6, dS=-45.7), "BMe3.NH3": dict(dH=-13.8, dS=-40.0),
       "BMe3.pyridine": dict(dH=-17.0, dS=-45.0), "BMe3.PMe3": dict(dH=-16.5, dS=-41.0),
       "BMe3.lutidine": dict(note="no adduct detectable (steric)"),
       "AlMe3.NMe3": dict(dH=-30.0, note="approx.")}


def load():
    return {os.path.basename(f)[:-5]: json.load(open(f)) for f in glob.glob(os.path.join(HERE, "dative_data", "*.json"))}


def G(d, solv, T=None, std="1M"):
    T = T or EPS_T[solv]
    key = f"{T:.2f}"
    g = (d["E_tz"] + d["E_d3"] + d["G_rrho"][key]) * HART
    if solv != "gas":
        g += d["dG_pcm"][solv] * HART
    if std == "1M":
        g += R * T * math.log(0.08314 * T)
    return g


def dG_bind(D, a, b, solv, T=None, std="1M"):
    ab = f"{a}.{b}"
    if not all(k in D for k in (a, b, ab)):
        return None
    return G(D[ab], solv, T, std) - G(D[a], solv, T, std) - G(D[b], solv, T, std)


def comp_key(D, b, S):
    for k in (f"{b}.{S}", f"{S}.{b}"):
        if k in D:
            return k
    return None


def main():
    D = load()
    out = {"have": sorted(D), "gas_check": {}, "solvents": {}}
    print(f"species done: {len(D)}/24")
    print("\nGas-phase check (298 K, 1 atm), kJ/mol")
    for k, e in EXP.items():
        a, b = k.split(".")
        g = dG_bind(D, a, b, "gas", 298.15, std="1atm")
        if g is None:
            continue
        exp_g = 4.184 * (e["dH"] - 298.15 * e["dS"] / 1000) if "dS" in e else None
        out["gas_check"][k] = dict(calc=g, exp=exp_g, note=e.get("note"))
        print(f"  {k:16s} calc {g:+7.1f}   exp {'' if exp_g is None else f'{exp_g:+7.1f}'}  {e.get('note','')}")
    for solv in ["apolar", "NH3", "SO2", "CO2"]:
        T = EPS_T[solv]
        print(f"\n{solv} (T={T:.0f} K): effective pair free energy, kJ/mol (1 M letters)")
        res = {}
        for a in ACIDS:
            for b in BASES:
                base = dG_bind(D, a, b, solv)
                if base is None:
                    continue
                note = None
                eff = base
                if solv != "apolar":
                    side, S = COMPETE[solv]
                    if side == "acid":
                        comp = dG_bind(D, a, S, solv) if S != b else None
                    else:
                        ck = comp_key(D, b, S)
                        comp = (G(D[ck], solv) - G(D[b], solv) - G(D[S], solv)) if ck else None
                    if comp is None:
                        note = f"competitor {S} complex not computed"
                    else:
                        if comp + -R * T * math.log(CONC[S]) < 0:  # site mostly occupied
                            eff = base - comp + R * T * math.log(CONC[S])
                            note = f"site held by {S}: {comp:+.1f} at 1 M"
                        else:
                            note = f"{S} binds weakly: {comp:+.1f} at 1 M"
                res[f"{a}.{b}"] = dict(dG=base, dG_eff=eff, note=note)
                print(f"  {a:6s} + {b:9s} {base:+7.1f}  eff {eff:+7.1f}  {note or ''}")
        # discrimination: best matched vs best mismatched partner, as an error rate
        if res:
            effs = sorted((v["dG_eff"], k) for k, v in res.items())
            print("  ranking:", ", ".join(f"{k} {v:+.0f}" for v, k in effs))
        out["solvents"][solv] = res
    json.dump(out, open(os.path.join(HERE, "dative_analysis.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
