"""WS4 task 2: DFT barriers of the energy currencies and the CO2 switch, with a copy of the shared ts_opt.py (main bf057ab4, C6 owns it)
plus small extensions in barrier.py (thiol nucleophile, S-S distance, kind "co2", two-NH3 relay = shuttle 7).
Usage: python tsrun.py NAME [...]   -> ts/NAME.json"""
import os, sys, math
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import barrier as B
sys.path.insert(0, "/home/user/nova/solvolysis"); import run as RUN
RUN.DATA = os.path.join(os.path.dirname(HERE), "edata")      # switch2 composite cache (energy.py / carbamate.py)
RUN.SOLVENTS["CO2"] = ("O=C=O", 240.0, 1.6, 14.0, "O=C=O")
B.APART, B.SOLV = {}, ""                                       # read by the shared ts_opt.py; not needed by the reactions here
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
    def gsolv(sv):             # analyze.G_solvent looks in RUN.DATA/gas, which the redirect above hides (-> None): same formula from edata
        hz, T, _, pv, _ = RUN.SOLVENTS[sv]; d = RUN.load(hz); g = d["G_rrho"]; k = min(g, key=lambda k: abs(float(k) - T))
        return (d["E_gas"] + d["E_d3"] + g[k]) * B.H2KJ + B.R * T * math.log(pv)
    analyze.G_solvent = gsolv
    if SOLV.get(name) == "CO2":
        from rdkit import Chem
        B.EPS_NH3 = 1.6
        def gco2(s, *_):
            s = Chem.MolToSmiles(Chem.MolFromSmiles(s)); d = RUN.load(s); g = d["G_rrho"]
            k = min(g, key=lambda k: abs(float(k) - B.T))
            G = (d["E_gas"] + d["E_d3"] + d["dG_pcm_svp"]["CO2"] + g[k]) * B.H2KJ + B.R * B.T * math.log(0.0831446 * B.T)
            return G - (B.R * B.T * math.log(24.0) if s == "O=C=O" else 0.0)
        analyze.G_solute = gco2; ts_opt.cat_G = gco2
    if name in B.REACTIONS and B.REACTIONS[name][3] == 7:      # two solvent NH3, each as pure liquid (not one species at 1 M)
        ts_opt.cat_G = lambda smi: 2 * analyze.G_solvent("NH3")
    return ts_opt


if __name__ == "__main__":
    for n in sys.argv[1:]: print(setup(n).run(n), flush=True)
