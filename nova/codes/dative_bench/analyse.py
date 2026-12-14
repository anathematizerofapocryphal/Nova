"""Compare dative binding (gas, 298 K, 1 atm) for each method against Brown's data.
dG = dE(method) + dG_rrho(xTB, 298 K); B3LYP-D3BJ from dative_data, others from dative_bench."""
import json, os
H = 2625.4996
D = os.path.dirname(os.path.abspath(__file__))
EXP = {"BMe3.NMe3": -16.6, "BMe3.NH3": -7.8, "BMe3.pyridine": -15.0, "BMe3.PMe3": -17.9}
def dd(n): return json.load(open(os.path.join(D, "..", "dative_data", n + ".json")))
def E(n, m):
    if m == "b3lyp-d3bj":
        d = dd(n); return d["E_tz"] + d["E_d3"]
    p = os.path.join(D, f"{n}__{m}.json")
    if not os.path.exists(p): return None
    d = json.load(open(p)); return d["E"] + d["E_disp"]
print(f"{'adduct':15s}{'exp':>7s}" + "".join(f"{m:>14s}" for m in ["b3lyp-d3bj", "pbe0-d3bj", "m062x-d3zero", "df-mp2"]))
err = {}
for ad, ex in list(EXP.items()) + [("AlMe3.NMe3", None)]:
    a, b = ad.split(".")
    g = (dd(ad)["G_rrho"]["298.15"] - dd(a)["G_rrho"]["298.15"] - dd(b)["G_rrho"]["298.15"]) * H
    row = []
    for m in ["b3lyp-d3bj", "pbe0-d3bj", "m062x-d3zero", "df-mp2"]:
        es = [E(x, m) for x in (ad, a, b)]
        if None in es: row.append(None); continue
        v = (es[0] - es[1] - es[2]) * H + g; row.append(v)
        if ex is not None: err.setdefault(m, []).append(v - ex)
    print(f"{ad:15s}{'' if ex is None else f'{ex:+7.1f}':>7s}" + "".join(f"{v:+14.1f}" if v is not None else f"{'.':>14s}" for v in row))
for m, e in err.items():
    print(f"mean signed error {m}: {sum(e)/len(e):+.1f} kJ/mol over {len(e)}")
