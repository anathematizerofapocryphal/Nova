"""NH3 attack on the O-alkyl CARBON (SN2) over the O-alkyl backbones of the registry: dG at 240 K, solutes 1 M, liquid NH3 from
its vapour pressure (solvolysis/analyze.py). Products are the neutral acids; losing the proton to NH3 makes every one MORE
downhill (not computed). Real phosphoramidate chain is -NH-P(O)R-O-CH2-NH-P-: its carbon sits between O and N, so it gets its
own model. Thermodynamics only, one GFN2 conformer per species."""
import sys, os, json, re, math
sys.path[:0] = [os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", d) for d in ("solvolysis", "translation", "acn")]
import numpy as np, run as RUN, analyze
from rdkit import Chem
from ts_opt import RCOV
import pyscf.lib as L
_nt = L.num_threads; L.num_threads = lambda n=None: _nt(1)
exec(re.search(r"def intact.*?return True\n", open("tautomers.py").read(), re.S).group(0))
exec(re.search(r"SS = .*?\+ SS[^\n]*\n", open("solventfree.py").read(), re.S).group(0).replace('    if s == "R3": return G(RING) / 3   # 1/3 mol of ring at 1 M\n', ''))
A = "CP(C)(=O)OCNP(C)(C)=O"
RX = [("carboxylic ester, O-CH3", "CC(=O)OC", "CC(=O)O", "CN"),
      ("boronate, O-CH3", "CB(OC)OC", "CB(O)OC", "CN"),
      ("phosphonate, O-CH3", "CP(=O)(OC)OC", "CP(=O)(O)OC", "CN"),
      ("phosphonate, O-CH2CH3 (primary alkyl)", "CP(=O)(OC)OCC", "CP(=O)(O)OC", "CCN"),
      ("phosphotriester, O-CH3", "COP(=O)(OC)OC", "COP(=O)(OC)O", "CN"),
      ("phosphoramidate diester, O-CH3", "COP(=O)(OC)NC", "COP(=O)(O)NC", "CN"),
      ("real phosphoramidate chain, P-O-CH2-NH-P", A, "CP(C)(=O)O", "NCNP(C)(C)=O"),
      ("same chain, NO NH3: splits to P-OH + CH2=N-P", A, "CP(C)(=O)O", "C=NP(C)(C)=O")]
out = {}
for n, r, p, q in RX:
    try:
        for s in (r, p, q):
            st = RUN.run_xtb(s)[1]
            if "FAILED" in st or not intact(s): raise RuntimeError(f"{s}: {st}, geometry not intact")
            if "imag=True" in st: print("  note: imaginary mode in", s)
            RUN.run_dft(s, {"NH3"})
        out[n] = round(G(p) + G(q) - G(r) - (0 if "NO NH3" in n else analyze.G_solvent("NH3")), 1); print(f"{n}: dG {out[n]}", flush=True)
    except Exception as e: out[n] = "FAILED " + repr(e)[:150]; print(n, out[n], flush=True)
    json.dump(out, open("oalkyl.json", "w"), indent=1)
