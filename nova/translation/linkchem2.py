"""Cross-check of the PN1 value (+58.7 at 1 M, +51.6 in neat NH3) that the reversibility screen rests on. Same level as linkchem.py.
  PN1b  a true mid-chain cut in a 3-P phosphazene chain (PN1 cut a 2-P chain next to its end cap)
  taut  the PN1 product H2N-PMe2=NMe against its tautomer HN=PMe2-NHMe (a lower tautomer lowers PN1 by the same amount)
Usage: python linkchem2.py   -> linkchem2.json"""
import sys, os, json, math
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "solvolysis"))
import run as RUN
from linkchem import G
REACT = {
    "PN1  2-P chain (original)": (["CP(C)(C)=NP(C)(C)=NC", "N"], ["CP(C)(C)=N", "NP(C)(C)=NC"]),
    "PN1b 3-P chain, inner P-N": (["CP(C)(C)=NP(C)(C)=NP(C)(C)=NC", "N"], ["CP(C)(C)=NP(C)(C)=N", "NP(C)(C)=NC"]),
    "taut H2N-PMe2=NMe -> HN=PMe2-NHMe": (["NP(C)(C)=NC"], ["N=P(C)(C)NC"]),
}
sp = sorted({s for r, p in REACT.values() for s in r + p}, key=len)
for s in sp: print(s, RUN.run_xtb(s)[1], flush=True)
import pyscf.lib as L
_nt = L.num_threads; L.num_threads = lambda n=None: _nt(1)
for s in sp: RUN.run_dft(s, {"NH3"}); print("dft done", s, flush=True)
out = {}
for n, (r, p) in REACT.items():
    d = sum(G(s, 240.0) for s in p) - sum(G(s, 240.0) for s in r)
    neat = d - (8.314462618e-3 * 240 * math.log(35) if "N" in r else 0)
    out[n] = dict(dG_1M=d, dG_neat=neat, conv=[RUN.load(s).get("gas_conv") for s in r + p], imag=[RUN.load(s).get("imag") for s in r + p])
    print(f"{n:36s} dG(240 K) 1 M {d:7.1f}  neat {neat:7.1f}", flush=True)
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "linkchem2.json"), "w"), indent=1)
