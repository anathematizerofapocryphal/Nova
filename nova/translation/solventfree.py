"""Can the NH3-track links break without any NH3? dG at 240 K, 1 M, same DFT composite as linkchem.py (PCM NH3).
Unimolecular eliminations, alkyl shift and ring closure. Thermodynamics only: no barriers, one GFN2 conformer each."""
import sys, os, json, math, re
sys.path[:0] = [os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", d) for d in ("solvolysis", "translation", "acn")]
import numpy as np, run as RUN
from rdkit import Chem
from ts_opt import RCOV
import pyscf.lib as L
_nt = L.num_threads; L.num_threads = lambda n=None: _nt(1)
exec(re.search(r"def intact.*?return True\n", open("tautomers.py").read(), re.S).group(0))
PA, SA, PN, BN = "CP(=O)(OC)NC", "CNS(=O)(=O)NC", "CP(C)(C)=NP(C)(C)=NC", "C[NH2+][BH2-][NH+](C)[BH3-]"
RX = [("BN2 -> MeNH=BH2 + MeNH2BH3", [BN], ["CNB", "C[NH2+][BH3-]"]),
      ("SA1 -> MeN=SO2 + MeNH2 (cuts S-N)", [SA], ["CN=S(=O)=O", "CN"]),
      ("PA1 -> MeP(O)=NMe + MeOH (cuts P-O)", [PA], ["CP(=O)=NC", "CO"]),
      ("PA1 -> CH2=P(O)OMe + MeNH2 (cuts P-N)", [PA], ["C=P(=O)OC", "CN"]),
      ("PA1 methyl shift O to N (cuts P-O-C)", [PA], ["CP(=O)(O)N(C)C"]),
      ("PN1 -> Me3P=NMe + Me2PN monomer", [PN], ["CP(C)(C)=NC", "CP(C)#N"]),
      ("PN1 -> Me3P=NMe + 1/3 cyclic trimer", [PN], ["CP(C)(C)=NC", "R3"]),
      # NOT solvent-free: NH3 attacks the O-CH3 carbon (SN2), which cuts the same P-O-C link that PA2 cuts at P
      ("PA1/PA2 dealkylation: +NH3 -> MeP(O)(OH)NHMe + MeNH2 (cuts C-O)", [PA, "NH3L"], ["CP(=O)(O)NC", "CN"]),
      # longer chain, so the unit removed is not next to both end caps; per ring multiply by 3
      ("PN1 3-P chain -> 2-P chain + 1/3 cyclic trimer", ["CP(C)(C)=NP(C)(C)=NP(C)(C)=NC"], [PN, "R3"])]
RING = "CP1(C)=NP(C)(C)=NP(C)(C)=N1"
SS = 8.314462618e-3 * 240 * math.log(0.0831446 * 240)
def G(s):
    if s == "NH3L": import analyze; return analyze.G_solvent("NH3")   # liquid NH3, vapour-pressure convention
    if s == "R3": return G(RING) / 3   # 1/3 mol of ring at 1 M
    d = RUN.load(s); k = min(d["G_rrho"], key=lambda k: abs(float(k) - 240.0))
    return (d["E_gas"] + d["E_d3"] + d["dG_pcm_svp"]["NH3"] + d["G_rrho"][k]) * 2625.4996 + SS   # gas 1 bar -> 1 M; matters because these reactions change the number of molecules
out = {}
for n, r, p in RX:
    try:
        for s in [RING if x == "R3" else x for x in r + p if x != "NH3L"]:
            st = RUN.run_xtb(s)[1]
            if "FAILED" in st or not intact(s): raise RuntimeError(f"{s}: xTB {st}, geometry not intact")
            if "imag=True" in st: print("  note: imaginary mode in", s)
            RUN.run_dft(s, {"NH3"})
        out[n] = round(sum(map(G, p)) - sum(map(G, r)), 1); print(n, "dG %.1f" % out[n], flush=True)
    except Exception as e: out[n] = "FAILED " + repr(e)[:150]; print(n, out[n], flush=True)
    json.dump(out, open("solventfree.json", "w"), indent=1)
