"""WS4 task 2: energy currency in liquid NH3 (240 K). Which activated monomer gives a -25 to -60 kJ/mol link-forming step?
Organic steps: solvolysis/run.py pipeline as translation/linkchem.py (GFN2 geometry + RRHO 240 K; B3LYP-D3BJ/def2-TZVP
gas + IEF-PCM(SVP, eps 22.4)); neutral closed-shell species only (the pipeline sets no charge), 1 M standard state.
Cu(II)->Cu(I) coupled steps: readout.py method (M06-2X/TZVP + PCM 22.4, 240 K) with the cluster-continuum proton
(NH4+(NH3)4 / (NH3)5 from inorganic/protonation) ; free NH3 counted as pure liquid (35 M).
Usage: python energy.py WORKER NWORKERS | report"""
import sys, os, json, shutil
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, "/home/user/nova/solvolysis"); sys.path.insert(0, "/home/user/nova/inorganic")
import run as RUN
RUN.DATA = os.path.join(HERE, "edata"); RUN.HERE = HERE
import pyscf.lib as L
_nt = L.num_threads; L.num_threads = lambda n=None: _nt(1)
HART, T, RG = 2625.4996, 240.0, 8.314462618e-3
# name: (reactants, products); every step forms one backbone link from an activated monomer
REACT = {
 "BN1 dehydrocoupling 2 MeNH2BH3 -> dimer + H2": (["C[NH2+][BH3-]", "C[NH2+][BH3-]"], ["C[NH2+][BH2-][NH+](C)[BH3-]", "[H][H]"]),
 "BN3 aminoborane MeNH=BH2 + MeNH2BH3 -> dimer": (["C[NH+]=[BH2-]", "C[NH2+][BH3-]"], ["C[NH2+][BH2-][NH+](C)[BH3-]"]),
 "BN4 aminoborane activation MeNH2BH3 -> MeNH=BH2 + H2": (["C[NH2+][BH3-]"], ["C[NH+]=[BH2-]", "[H][H]"]),
 "BN5 B-OMe aminolysis (MeOH leaves)": (["C[NH2+][BH2-]OC", "CN"], ["C[NH2+][BH2-]NC", "CO"]),
 "BN6 B-SMe aminolysis (MeSH leaves)": (["C[NH2+][BH2-]SC", "CN"], ["C[NH2+][BH2-]NC", "CS"]),
 "PP1 phosphonic anhydride aminolysis (P-O-P)": (["COP(C)(=O)OP(C)(=O)OC", "CN"], ["CNP(C)(=O)OC", "COP(C)(=O)O"]),
 "PP2 imidodiphosphonate aminolysis (P-N-P)": (["COP(C)(=O)NP(C)(=O)OC", "CN"], ["CNP(C)(=O)OC", "COP(C)(=O)N"]),
 "PP3 phosphoryl imidazolide aminolysis": (["COP(C)(=O)n1ccnc1", "CN"], ["CNP(C)(=O)OC", "c1c[nH]cn1"]),
 "PP4 acyl phosphonate (mixed anhydride) aminolysis": (["CC(=O)OP(C)(=O)OC", "CN"], ["CNP(C)(=O)OC", "CC(=O)O"]),
 "IM1 O-phosphoryl imidate aminolysis (acetamide leaves)": (["CC(=N)OP(C)(=O)OC", "CN"], ["CNP(C)(=O)OC", "CC(N)=O"]),
 "IM2 N-sulfonyl imidazole aminolysis": (["CNS(=O)(=O)n1ccnc1", "CN"], ["CNS(=O)(=O)NC", "c1c[nH]cn1"]),
 "IM3 N-sulfonyl amidine aminolysis (acetamidine leaves)": (["CC(N)=NS(=O)(=O)NC", "CN"], ["CNS(=O)(=O)NC", "CC(=N)N"]),
 "IM4 sulfamoyl fluoride aminolysis (HF leaves, neutral)": (["CNS(=O)(=O)F", "CN"], ["CNS(=O)(=O)NC", "F"]),
 "SS1 pyridyl disulfide exchange": (["CSSc1ccccn1", "CS"], ["CSSC", "S=c1cccc[nH]1"]),
 "SS2 trisulfide -> disulfide (persulfide leaves)": (["CSSSC", "CS"], ["CSSC", "CSS"]),
 "SS3 thiosulfonate exchange (sulfinic acid leaves)": (["CS(=O)(=O)SC", "CS"], ["CSSC", "CS(=O)O"]),
 "SN1 sulfenamide from thiosulfonate": (["CS(=O)(=O)SC", "CN"], ["CSNC", "CS(=O)O"]),
}
CU = {"MeSSMe": ("CSSC", 1, 0), "MePHO": ("CO[PH](C)=O", 2, 0), "MePN": ("CNP(C)(=O)OC", 1, 0)}
CUR = {"CU1 2Cu(II) + 2 MeSH -> 2Cu(I) + MeSSMe + 2H+": ({"C:Cu2:NH3": 2, "L:MeSH": 2, "P:(NH3)5": 2},
                                                       {"C:Cu:NH3": 2, "L:MeSSMe": 1, "P:NH4+(NH3)4": 2, "NH3liq": 4}),
       "CU2 2Cu(II) + H-phosphinate + MeNH2 -> 2Cu(I) + P-N + 2H+": ({"C:Cu2:NH3": 2, "L:MePHO": 1, "L:MeNH2": 1, "P:(NH3)5": 2},
                                                       {"C:Cu:NH3": 2, "L:MePN": 1, "P:NH4+(NH3)4": 2, "NH3liq": 4})}


def organic():
    return sorted({s for r, p in REACT.values() for s in r + p}, key=len)


def gorg(smi):
    d = RUN.load(smi); g = d["G_rrho"]; key = min(g, key=lambda k: abs(float(k) - T))
    return (d["E_gas"] + d["E_d3"] + d["dG_pcm_svp"]["NH3"] + g[key]) * HART


def gcu(n):
    c = RG * T * np.log(0.082057 * T)                        # 1 atm -> 1 M
    if n == "NH3liq": return json.load(open(os.path.join(HERE, "cu", "L_NH3.json")))["G"] + c + RG * T * np.log(35.0)
    if n.startswith("P:"):
        import re
        return json.load(open("/home/user/nova/inorganic/protonation/" + re.sub(r"[()+]", "_", n[2:]) + ".json"))["G"] + c
    return json.load(open(os.path.join(HERE, "cu", n.replace(":", "_") + ".json")))["G"] + c


# review fix 1: leaving group HA is deprotonated by NH3 (-> NH4+ A-). Correction = -RT ln(1 + exp(-dG_dep/RT)),
# dG_dep from acidswitch.py phase NH3 (cluster-continuum, M06-2X; mixed with the B3LYP step energy: stated caveat).
LG = {"IM4": "HF", "PP1": "MePO2OH", "PP4": "AcOH", "SS3": "MeSO2H", "SN1": "MeSO2H", "SS1": "pyS=", "SS2": "MeSSH"}
DEP = {"HF": "F-", "MePO2OH": "MePO2O-", "AcOH": "acetate", "MeSO2H": "MeSO2-", "pyS=": "pyS-", "MeSSH": "MeSS-"}


def report():
    out = {}
    try: A = json.load(open(os.path.join(HERE, "acidswitch.json")))
    except Exception: A = {}
    for k, (r, p) in REACT.items():
        try:
            dn = len(p) - len(r); out[k] = sum(map(gorg, p)) - sum(map(gorg, r)) + dn * RG * T * np.log(0.082057 * T)
        except Exception: out[k] = None
        lg = LG.get(k[:3].strip()) or LG.get(k[:4].strip())
        if lg and out[k] is not None:
            dd = A.get(f"NH3 deprot {lg}->{DEP[lg]}")
            out[k + " [+ LG deprot. in NH3, +-10]"] = None if dd is None else out[k] - RG * T * np.log1p(np.exp(-dd / (RG * T)))
    for k, (r, p) in CUR.items():
        try: out[k] = sum(v * gcu(n) for n, v in p.items()) - sum(v * gcu(n) for n, v in r.items())
        except Exception: out[k] = None
    for k, v in out.items(): print(f"{k:58s} {'pending' if v is None else f'{v:8.1f}'}")
    json.dump(out, open(os.path.join(HERE, "energy.json"), "w"), indent=1)


if __name__ == "__main__":
    if sys.argv[1] == "report": report(); sys.exit()
    if sys.argv[1] == "xtb":
        for s in organic(): RUN.run_xtb(s); print("xtb", s, flush=True)
        sys.exit()
    import readout as R, ckpt
    R.OUT = os.path.join(HERE, "cu"); R.LIGANDS.update(CU); R.dft = ckpt.dft_tagged; RUN.run_dft = ckpt.run_dft
    jobs = [("cu", n) for n in ("L:MeSSMe", "L:MePHO", "L:MePN")] + [("org", s) for s in organic()]
    os.makedirs(os.path.join(HERE, "eclaim"), exist_ok=True)
    for kind, s in jobs:
        c = os.path.join(HERE, "eclaim", RUN.sid(s))
        try: os.mkdir(c)
        except FileExistsError: continue
        try:
            if kind == "cu": ckpt.TAG = "cu_" + s.replace(":", "_"); R.species(s); ckpt.clean(ckpt.TAG)
            else:
                RUN.run_xtb(s); RUN.run_dft(s, {"NH3"}); ckpt.clean(RUN.sid(s)); shutil.rmtree(os.path.join(HERE, "work", RUN.sid(s)), ignore_errors=True)
            print("done", s, flush=True)
        except Exception as ex: print(f"{s}: FAILED {ex!r}", flush=True)
    print("ALLDONE", flush=True)
