import sys, os; sys.path[:0] = [os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", d) for d in ("solvolysis", "translation", "acn")]
import run as RUN,analyze as A,math
from reactions import SOLVENTS
import pyscf.lib as L
_nt=L.num_threads; L.num_threads=lambda n=None:_nt(1)
print(RUN.run_xtb("CNB")); RUN.run_dft("CNB",{"NH3"}); T=240.0
def G(s):
    if s=="N": return A.G_solvent("NH3")
    d=RUN.load(s); k=min(d["G_rrho"],key=lambda k:abs(float(k)-T))
    return (d["E_gas"]+d["E_d3"]+d["dG_pcm_svp"]["NH3"]+d["G_rrho"][k])*2625.4996+8.314462618e-3*T*math.log(.0831446*T)
ch="C[NH2+][BH2-][NH+](C)[BH3-]"
print("xyz\n",RUN.load("CNB")["xyz"])
for n,r,p in (("BN2 ammonolysis (table)",[ch,"N"],["C[NH2+][BH2-]N","C[NH2+][BH3-]"]),("product -> MeNH-BH2 + NH3",["C[NH2+][BH2-]N"],["CNB","N"]),("chain -> MeNH-BH2 + MeNH2BH3 (no NH3 used)",[ch],["CNB","C[NH2+][BH3-]"]),("MeNH2BH3 -> MeNH-BH2 + H2",["C[NH2+][BH3-]"],["CNB","[H][H]"])):
    print(n,"dG %.1f"%(sum(map(G,p))-sum(map(G,r))),flush=True)
import json; sh={(c["solvent"],c["reaction"]):c["shift"] for c in json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "tautomers.json")))["_reaction_shifts"]}
for n,s,r,p in RUN.reactions():
    if (s,n) in sh:
        g=lambda x:A.G_solvent(s) if x==SOLVENTS[s][0] else A.G_solute(x,s); d=sum(map(g,p))-sum(map(g,r))-(0 if SOLVENTS[s][0] in r else A.G_solvent(s))
        print(s,n,"old %.1f new %.1f"%(d,d+sh[(s,n)]))
