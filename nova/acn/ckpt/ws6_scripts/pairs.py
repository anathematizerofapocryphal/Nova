# closest contact for EVERY fragment pair, relative to covalent bond length (<1.3 = bonded/overlapping). Old embed() vs new place().
import sys,numpy as np
sys.path.insert(0,"/home/user/nova/acn"); import ts_opt as T, barrier as B
from rdkit import Chem
def worst(sy,X,fr):
    o={}
    for p in range(len(fr)):
        for q in range(p+1,len(fr)):
            o[f"{p}-{q}"]=min(np.linalg.norm(X[i]-X[j])/(T.RCOV[sy[i]]+T.RCOV[sy[j]]) for i in fr[p] for j in fr[q])
    return o
nb=0; allnew=[]
for n in B.REACTIONS:
    nu,el,k,sh=B.REACTIONS[n]; r,p,(a,b),form,brk=B.build(nu,el,k,sh)
    if sh in (2,3,4): form=[form[0]]+form[2:]
    fr=Chem.GetMolFrags(r); pre=[(a,b,2.9)]+[(i,j,1.95) for i,j,_ in form[1:]]
    sy,X=B.embed(r,3); old=worst(sy,X,fr); new={}
    for t in range(3):
        for kk,v in worst(sy,T.place(sy,X,fr,pre,3+t,nstart=4)[0],fr).items(): new[kk]=min(v,new.get(kk,9))
    allnew+=new.values(); bad=[k for k,v in old.items() if v<1.3]
    if bad or min(new.values())<1.3 or n.startswith("amm"): print(f"{n:38s} old "+" ".join(f"{k}:{v:.2f}" for k,v in old.items())+"   new "+" ".join(f"{k}:{v:.2f}" for k,v in new.items()),"OLD OVERLAP "+",".join(bad) if bad else "",flush=True)
print("new: lowest ratio over all reactions, pairs and 3 seeds = %.2f"%min(allnew))
