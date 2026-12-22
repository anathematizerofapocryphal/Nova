"""WS4 task 2: DFT barriers of the energy currencies and the CO2 switch, with a copy of acn/ts_opt.py (main 7be06d7)
plus three small extensions in barrier.py (thiol nucleophile, S-S distance, kind "co2").
Usage: python tsrun.py NAME [...]   -> ts/NAME.json"""
import os, sys, math
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import barrier as B
sys.path.insert(0, "/home/user/nova/solvolysis"); import run as RUN
RUN.DATA = os.path.join(os.path.dirname(HERE), "edata")      # switch2 composite cache (energy.py / carbamate.py)
RUN.SOLVENTS["CO2"] = ("O=C=O", 240.0, 1.6, 14.0, "O=C=O")
B.SHUTTLE[7] = "N.N"                                           # two NH3 in a chain
B.SHUTTLE[6] = "NC"                                            # second methylamine as relay (N first)
B.REACTIONS.update({"IM2_NH3_shuttle": ("N", "CNS(=O)(=O)n1ccnc1", "subst:[S:1]-[n:2]", 1),     # lifetime in liquid NH3
    "PP3_NH3_shuttle": ("N", "COP(C)(=O)n1ccnc1", "subst:[P:1]-[n:2]", 1),
    "IM2_NH3_shuttle2": ("N", "CNS(=O)(=O)n1ccnc1", "subst:[S:1]-[n:2]", 7),
    "PP3_NH3_shuttle2": ("N", "COP(C)(=O)n1ccnc1", "subst:[P:1]-[n:2]", 7)})
B.REACTIONS.update({                                           # ordered by value (queue.sh runs them in this order)
    "IM2_MeNH2_shuttle": ("CN", "CNS(=O)(=O)n1ccnc1", "subst:[S:1]-[n:2]", 1),
    "PP3_MeNH2_shuttle": ("CN", "COP(C)(=O)n1ccnc1", "subst:[P:1]-[n:2]", 1),
    "SS1_MeSH_shuttle": ("CS", "CSSc1ccccn1", "subst:[S:1](-[CH3])-[S:2]-c", 1),
    "C1_MeNH2_CO2_amine": ("CN", "O=C=O", "co2", 6),
    "IM4_MeNH2_shuttle": ("CN", "CNS(=O)(=O)F", "subst:[S:1]-[F:2]", 1),
    "PP4_MeNH2_shuttle": ("CN", "CC(=O)OP(C)(=O)OC", "subst:[P:1]-[O:2]-C(C)=O", 1),
    "C1_MeNH2_NH3_shuttle": ("CN", "O=C=O", "co2", 1),
    "IM2_MeNH2_direct": ("CN", "CNS(=O)(=O)n1ccnc1", "subst:[S:1]-[n:2]", 0)})
SOLV = {"C1_MeNH2_CO2_amine": "CO2"}


def setup(name):
    """Liquid-CO2 jobs: PCM eps 1.6 for the TS; separated reactants from the carbamate.py cache (1 M; CO2 = pure liquid)."""
    import analyze, ts_opt
    if SOLV.get(name) == "CO2":
        from rdkit import Chem
        B.EPS_NH3 = 1.6
        def gco2(s, *_):
            s = Chem.MolToSmiles(Chem.MolFromSmiles(s)); d = RUN.load(s); g = d["G_rrho"]
            k = min(g, key=lambda k: abs(float(k) - B.T))
            G = (d["E_gas"] + d["E_d3"] + d["dG_pcm_svp"]["CO2"] + g[k]) * B.H2KJ + B.R * B.T * math.log(0.0831446 * B.T)
            return G - (B.R * B.T * math.log(24.0) if s == "O=C=O" else 0.0)
        analyze.G_solute = gco2; ts_opt.cat_G = gco2
    if not hasattr(ts_opt, 'WS4'): ts_opt.soft_scan = checked_scan(ts_opt); ts_opt.WS4 = True
    return ts_opt


def bonds_ok(mol, X):
    """All bonds of mol present in geometry X (< 1.3 x covalent-radius sum)."""
    from rdkit import Chem
    import numpy as np
    r = Chem.GetPeriodicTable().GetRcovalent
    return all(np.linalg.norm(X[b.GetBeginAtomIdx()] - X[b.GetEndAtomIdx()])
               < 1.3 * (r(b.GetBeginAtom().GetSymbol()) + r(b.GetEndAtom().GetSymbol())) for b in mol.GetBonds())


def checked_scan(ts_opt, seeds=(3, 5, 7, 11, 13, 17, 19, 23)):
    """soft_scan, repeated over embedding seeds until the reactant AND product complexes have the intended bonds.
    (22 Dec: SS1 with seed 3 had fallen apart before the scan started.) A stored ts_guess.xyz is never replaced."""
    orig, emb = ts_opt.soft_scan, B.embed
    def scan(name, wd):
        sf = os.path.join(wd, "seed.txt")
        if os.path.exists(os.path.join(wd, "ts_guess.xyz")):
            use = [int(open(sf).read())] if os.path.exists(sf) else [3]
        else: use = list(seeds)
        nu, el, kind, sh = B.REACTIONS[name]; rmol, pmol, *_ = B.build(nu, el, kind, sh)
        for sd in use:
            B.embed = lambda m, _s, sd=sd: emb(m, sd)
            try: out = orig(name, wd)
            except Exception as ex:
                print(f"{name} seed {sd}: scan failed {ex!r}"[:200], flush=True); continue
            finally: B.embed = emb
            if len(use) == 1: return out
            ok = [bonds_ok(m, B.read_xyz(os.path.join(wd, f"{t}.xtbopt.xyz"))[1]) for m, t in ((rmol, "r"), (pmol, "p"))]
            sc = [(e - out[3][0]) * 627.5 for e in out[3]]
            print(f"{name} seed {sd}: reactant ok {ok[0]}, product ok {ok[1]}, max at step {out[2]}: {max(sc):.0f} kcal", flush=True)
            if all(ok) and 0 < out[2] < len(sc) - 1:
                open(sf, "w").write(str(sd)); return out
        raise RuntimeError(f"{name}: no seed gives intact reactant and product complexes")
    return scan


if __name__ == "__main__":
    for n in sys.argv[1:]: print(setup(n).run(n), flush=True)
