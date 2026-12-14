"""WS4 'if time remains': CO2 + amine letter <-> carbamic acid / carbamate as a non-proton switch.
Pipeline as energy.py (GFN2 + RRHO; B3LYP-D3BJ/def2-TZVP + IEF-PCM SVP), solvents: liquid CO2 (240 K, eps 1.6,
CO2 as pure liquid 24 M) and NH3 (240 K, eps 22.4, dissolved CO2 at 1 M). Neutral species; the ion pair
MeNH3+ . MeNHCOO- is one neutral complex.   Usage: python carbamate.py WORKER NWORKERS | report"""
import sys, os, json, shutil
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, "/home/user/nova/solvolysis")
import run as RUN
RUN.DATA = os.path.join(HERE, "edata"); RUN.HERE = HERE
RUN.SOLVENTS["CO2"] = ("O=C=O", 240.0, 1.6, 14.0, "O=C=O")
import pyscf.lib as L
_nt = L.num_threads; L.num_threads = lambda n=None: _nt(1)
HART, T, RG = 2625.4996, 240.0, 8.314462618e-3
REACT = {"C1 MeNH2 + CO2 -> MeNHCOOH": (["CN", "O=C=O"], ["CNC(=O)O"]),
         "C2 2 MeNH2 + CO2 -> MeNH3+ . MeNHCOO- (ion pair)": (["CN", "CN", "O=C=O"], ["C[NH3+].CNC(=O)[O-]"]),
         "C3 Me2NH + CO2 -> Me2NCOOH": (["CNC", "O=C=O"], ["CN(C)C(=O)O"]),
         "C4 imidazole + CO2 -> N-carboxyimidazole": (["c1c[nH]cn1", "O=C=O"], ["O=C(O)n1ccnc1"]),
         "C5 phosphoramidate N-H + CO2 -> N-carboxy": (["CNP(C)(=O)OC", "O=C=O"], ["CN(C(=O)O)P(C)(=O)OC"]),
         "C6 sulfamide N-H + CO2 -> N-carboxy": (["CNS(=O)(=O)NC", "O=C=O"], ["CN(C(=O)O)S(=O)(=O)NC"]),
         "C7 MeSH + CO2 -> MeS-COOH": (["CS", "O=C=O"], ["CSC(=O)O"])}


def G(smi, solv):
    d = RUN.load(smi); g = d["G_rrho"]; key = min(g, key=lambda k: abs(float(k) - T))
    return (d["E_gas"] + d["E_d3"] + d["dG_pcm_svp"][solv] + g[key]) * HART


if __name__ == "__main__":
    if sys.argv[1] == "report":
        out = {}
        for k, (r, p) in REACT.items():
            for solv in ("CO2", "NH3"):
                try:
                    dG = sum(G(s, solv) for s in p) - sum(G(s, solv) for s in r) + (len(p) - len(r)) * RG * T * np.log(0.082057 * T)
                    if solv == "CO2": dG -= RG * T * np.log(24.0)           # CO2 reactant is the pure liquid
                    out[f"{k} [{solv}]"] = dG
                except Exception: out[f"{k} [{solv}]"] = None
        for k, v in out.items(): print(f"{k:62s} {'pending' if v is None else f'{v:8.1f}'}")
        json.dump(out, open(os.path.join(HERE, "carbamate.json"), "w"), indent=1); sys.exit()
    import ckpt; RUN.run_dft = ckpt.run_dft
    os.makedirs(os.path.join(HERE, "eclaim"), exist_ok=True)
    for s in sorted({s for r, p in REACT.values() for s in r + p}, key=len):
        c = os.path.join(HERE, "eclaim", "c" + RUN.sid(s))
        try: os.mkdir(c)
        except FileExistsError: continue
        try: RUN.run_xtb(s); RUN.run_dft(s, {"CO2", "NH3"}); ckpt.clean(RUN.sid(s)); shutil.rmtree(os.path.join(HERE, "work", RUN.sid(s)), ignore_errors=True); print("done", s, flush=True)
        except Exception as ex: print(f"{s}: FAILED {ex!r}", flush=True)
    print("ALLDONE", flush=True)
