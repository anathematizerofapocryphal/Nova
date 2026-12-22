"""Two-stage RESP fit (hyperbolic restraint a=0.0005 then 0.001, b=0.1) to the HF/6-31G* potentials from qm.py.
fit(mol) -> charges, rel. RMS. Symmetry-equivalent atoms share a charge. unit: ring + ester + one alkyne (2 C) is neutral."""
import os,json,numpy as np
from rdkit import Chem
H=os.path.dirname(os.path.abspath(__file__)); A0=.52917721
def solve(A,V,cls,con,a,fix={}):
    n=max(cls)+1; T=np.zeros((A.shape[1],n)); T[np.arange(len(cls)),cls]=1; B=A@T; hv=np.array([a[i] for i in range(n)]); q=np.zeros(n)
    C=np.array([T.T@c for c,_ in con]+[np.eye(n)[i] for i in fix]); d=np.array([v for _,v in con]+list(fix.values())); m=len(d); b=B.T@V; M0=B.T@B
    for _ in range(200):
        M=np.block([[M0+np.diag(hv/np.sqrt(q*q+.01)),C.T],[C,np.zeros((m,m))]]); x=np.linalg.lstsq(M,np.r_[b,d],rcond=None)[0][:n]
        if abs(x-q).max()<1e-7: break
        q=x
    return T@x,x
def fit(n):
    z=np.load(H+f"/esp_{n}.npz"); r=[json.loads(l) for l in open(H+"/qm.jsonl")]; r=[x for x in r if x["item"]=="resp:"+n][0]
    m=Chem.AddHs(Chem.MolFromSmiles(r["smi"])); s=r["s"]; A=A0/np.linalg.norm(z["G"][:,None]-z["X"][None],axis=2); V=z["V"]
    rk=list(Chem.CanonicalRankAtoms(m,breakTies=False)); con=[(np.ones(len(s)),0.)]
    if n=="unit":
        alk=[a.GetIdx() for a in m.GetAtoms() if a.GetHybridization()==Chem.HybridizationType.SP]
        for i in alk: rk[i]=rk[alk[0]]
        core=m.GetSubstructMatch(Chem.MolFromSmarts("c1c(C(=O)OCCOC)cccc1")); core=set(core)|{b.GetIdx() for i in core for b in m.GetAtomWithIdx(i).GetNeighbors() if b.GetSymbol()=="H"}
        assert len(core)==6+7+3+7,len(core); c=np.zeros(len(s)); c[list(core)]=1; c[alk[:2]]=1; con.append((c,0.))
    u=sorted(set(rk)); cls=np.array([u.index(k) for k in rk]); el=[s[list(cls).index(i)] for i in range(len(u))]
    a1=[0. if e=="H" else 5e-4 for e in el]; q,x=solve(A,V,cls,con,a1)
    sp3={cls[a.GetIdx()] for a in m.GetAtoms() if a.GetSymbol()=="C" and a.GetHybridization()==Chem.HybridizationType.SP3}|{cls[b.GetIdx()] for a in m.GetAtoms() if a.GetSymbol()=="C" and a.GetHybridization()==Chem.HybridizationType.SP3 for b in a.GetNeighbors() if b.GetSymbol()=="H"}
    if sp3 and n not in("chcl3",) and len(sp3)<len(u):
        q,_=solve(A,V,cls,con,[0. if e=="H" else 1e-3 for e in el],{i:x[i] for i in range(len(u)) if i not in sp3})
    return m,s,q,float(np.sqrt(((A@q-V)**2).sum()/(V**2).sum()))
if __name__=="__main__":
    import sys
    for n in sys.argv[1:]:
        m,s,q,e=fit(n); print(n,"rel RMS",round(e,3),"sum",round(q.sum(),5),[(a,round(float(c),3)) for a,c in zip(s,q)][:20])
