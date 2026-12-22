"""Container 8 (22 Dec): paper screen for folding, before explicit-solvent MD. Bill = N * rotors * dS * T; pay = Hildebrand burial,
V*(d_group - d_solvent)^2, all groups fully buried (optimistic; a real 12-mer buries maybe half). Order of magnitude only.
Entropy per backbone rotor: 3-fold rotor frozen to one state = R ln3 = 9.1 J/mol/K at most, 4.5 taken as the low end.
mPE's near-free ring twist held to about +-25 deg: R ln(360/50) = 16; range 12-18 per link.
Side groups: Fedors group contributions (values from memory, check before quoting). mPE ring + alkyne: d = 20, V = 90 (liquid aromatics).
Solvents: HANDOFF_DETAILED 1.2; acetonitrile 24.3 and chloroform 19.0 are handbook values from memory. Writes screen8.json."""
import json,os,sys,numpy as np
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from run import seqs
F=dict(CH3=(1125,33.5),CH2=(1180,16.1),CH=(820,-1.0),CN=(6100,24.0),SH=(3450,28.0),C_=(1030,-5.5),CH_=(1030,13.5),NH=(2000,4.5),N_=(2800,5.0),ring=(250,16.0),conj=(400,-2.2))
G=dict(a=["CH2","CH","CH3","CH3"],p=["CH2","CN"],s=["CH2","SH"],b=["CH2","C_","CH_","CH_","NH","N_","ring","conj","conj"])
L={}
for k,g in G.items():
    e=sum(F[x][0] for x in g)*4.184; v=sum(F[x][1] for x in g); L[k]=(round((e/v)**.5,1),round(v,1))
SOL={"acetonitrile 298":(24.3,298),"chloroform 298":(19.0,298),"NH3 240":(29.2,240),"S8 400":(25.6,400),"C2H6 184":(15.5,184),"CH4 111":(13.9,111),"N2 77":(11.9,77)}
ROT=dict(peptide=2,aminoborane=2,mixPA_BN_one=2.25,phosphoramidate=4,thiazyl_phos=4)
u=lambda V,d,ds:V*(d-ds)**2*1e-3
print("side groups (delta, V):",L); out=dict(letters=L,rows=[])
for s,(ds,T) in SOL.items():
    r=[("mPE",12,(11*12*T/1e3,11*18*T/1e3),[12*u(90,20,ds)]*8)]
    for f,n in ROT.items(): r.append((f,12,(12*n*4.5*T/1e3,12*n*9.1*T/1e3),[sum(u(L[c][1],L[c][0],ds) for c in q) for q in seqs(f,12)[:8]]))
    print(f"\n{s} K  burial per group kJ/mol:",{k:round(u(v,d,ds),1) for k,(d,v) in L.items()},"mPE unit",round(u(90,20,ds),1))
    for f,n,(lo,hi),p in r:
        p=np.array(p); out["rows"].append(dict(solvent=s,family=f,bill=[round(lo),round(hi)],pay=[round(float(p.min())),round(float(np.median(p))),round(float(p.max()))],ratio=round(float(np.median(p))/lo,2)))
        x=out["rows"][-1]; print(f"  {f:16s} bill {x['bill']}  pay min/med/max {x['pay']}  best-case ratio {x['ratio']}")
print("\ncoordinator's bill check, 12-mer at 15-25 J/mol/K:",{T:[round(12*15*T/1e3),round(12*25*T/1e3)] for T in (77,94,200,240,273,400,450)})
print("sequences",{f:seqs(f,12)[:8] for f in ("aminoborane","thiazyl_phos")})
json.dump(out,open("screen8.json","w"),indent=0)
