"""Effective l12 of alkanes with each cold solvent, from reference mixture equations of state (GERG-2008 family in CoolProp,
fitted to measured VLE), extracted with the same Flory-Huggins chi expression that eng_analyze.py uses. Solute at x = 1e-4.
Pure solute = subcooled/saturated liquid. ln gamma_inf = ln(1/r) + 1 - 1/r ... in FH form: ln a2 - ln x2 = ln r + 1 - r + r chi."""
import json, numpy as np, CoolProp.CoolProp as C, CoolProp as CPm
R = 8.314
S = [("Nitrogen", 77), ("Methane", 94), ("Methane", 111), ("Ethane", 94), ("Ethane", 184), ("CarbonDioxide", 220), ("CarbonDioxide", 250), ("CarbonDioxide", 280)]
G = ["Nitrogen", "Methane", "Ethane", "Propane", "IsoButane", "n-Butane", "Isopentane", "n-Pentane"]
def pure(f, T):
    a = CPm.AbstractState("HEOS", f); a.update(CPm.QT_INPUTS, 0, T); V = 1e6 / a.rhomolar()
    g = CPm.AbstractState("HEOS", f); g.update(CPm.QT_INPUTS, 1, T)
    return V, np.sqrt((g.hmolar() - a.hmolar() - R * T) / V), a.p()
out = {}
for s, T in S:
    V1, d1, p1 = pure(s, T)
    for g in G:
        if g == s: continue
        try:
            Tt = C.PropsSI("Tcrit", g)
            if T > 0.95 * Tt: continue
            Tl = max(T, C.PropsSI("Ttriple", g) + 0.1)          # subcooled solutes: liquid properties taken at the triple point
            V2, d2, p2 = pure(g, Tl)
            P = max(p1, 1e5) * 1.02
            for o in (f"{s}&{g}", f"{g}&{s}"):
                try: m = CPm.AbstractState("HEOS", o); break
                except Exception: m = None
            if m is None: continue
            i = 0 if o.startswith(g) else 1; x = [1e-4 if j == i else 1 - 1e-4 for j in (0, 1)]
            m.set_mole_fractions(x); m.specify_phase(CPm.iphase_liquid); m.update(CPm.PT_INPUTS, P, T)
            q = CPm.AbstractState("HEOS", g); q.specify_phase(CPm.iphase_liquid); q.update(CPm.PT_INPUTS, P, T)
            lg = np.log(m.fugacity_coefficient(i) / q.fugacity_coefficient(0))
            r = V2 / V1; chi = (lg - np.log(r) - 1 + r) / r
            l = (chi * R * T / V1 - (d1 - d2) ** 2) / (2 * d1 * d2)
            out[f"{s}:{T}:{g}"] = dict(lngam=float(lg), chi=float(chi), l12=float(l), d1=float(d1), d2=float(d2), subcooled=bool(Tl > T))
            print(f"{s:13s} {T:5} {g:10s} ln g {lg:6.2f}  chi {chi:5.2f}  d1 {d1:.1f} d2 {d2:.1f}  l12 {l:+.3f} {'subcooled' if Tl > T else ''}")
        except Exception as e: print(s, T, g, "fail", str(e)[:80])
json.dump(out, open("gerg_l12.json", "w"), indent=0)
