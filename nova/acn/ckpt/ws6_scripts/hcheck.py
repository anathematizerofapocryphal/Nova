# All-atom check: bonds in each geometry vs the bonds of the intended reactant and product (H included).
import sys,os,glob,re,numpy as np
sys.path.insert(0,"/home/user/nova/acn"); import barrier as B
from rdkit import Chem
R={"H":.31,"B":.84,"C":.76,"N":.71,"O":.66,"P":1.07,"S":1.05}
W="/home/user/nova/acn/work_tsopt/"
bonds=lambda m:{tuple(sorted((b.GetBeginAtomIdx(),b.GetEndAtomIdx()))) for b in m.GetBonds()}
for w in sorted(glob.glob(W+"*/")):
    n=os.path.basename(w[:-1])
    r,p,(a,b),form,brk=B.build(*B.REACTIONS[n]); br,bp=bonds(r),bonds(p)
    keep=br&bp; allowed=br|bp|{tuple(sorted(f[:2])) for f in form}|{tuple(sorted(f)) for f in brk}
    print("==",n,"form",[f[:2] for f in form],"break",list(brk))
    S=sorted(glob.glob(w+"s*.xtbopt.xyz"),key=lambda f:int(re.findall(r"s(\d+)\.",os.path.basename(f))[0]))
    prev=None
    for f in [w+x for x in ("r0.xyz","r.xtbopt.xyz","p.xtbopt.xyz")]+S+[w+x for x in ("ts_guess.xyz","ts_round1.xyz","ts_last.xyz","ts_conv.xyz","ts_dft.xyz")]:
        if not os.path.exists(f): continue
        sy,X,_=B.read_xyz(f); D=np.linalg.norm(X[:,None]-X[None],axis=2); N=len(sy)
        now={(i,j) for i in range(N) for j in range(i+1,N) if D[i,j]<1.25*(R[sy[i]]+R[sy[j]]) and not(sy[i]=="H"==sy[j])}
        lab=lambda s:[f"{sy[i]}{i}-{sy[j]}{j} {D[i,j]:.2f}" for i,j in sorted(s)]
        msg=(str(sorted(now-allowed)),str(sorted(keep-now)))
        t=os.path.basename(f)
        if t.startswith("s") and msg==prev: continue
        print(f"  {t:16s}","OK" if msg==("[]","[]") else f"EXTRA {lab(now-allowed)} LOST {lab(keep-now)}"); prev=msg
