"""Container 8 (22 Dec): which collective variable separates the mPE helix from the metadynamics (MTD) minima?
Uses saved structures only (built helices, ck8 minima). Writes cv8.json."""
import os,sys,json,glob,gzip,numpy as np
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import ctrl,pipe2 as pp
fs=pp.fs; W=pp.WORK.replace("f2work2","f2work8"); m,bb,_=fs.build("mPE","t"*12); nat=m.GetNumAtoms(); Z=np.array([a.GetMass() for a in m.GetAtoms()])
ring={r:a for r,a in bb[::3]}; B=[a for _,a in bb]
def rd(L): return np.array([[float(v) for v in l.split()[1:4]] for l in L[2:2+nat]])
def rmsd(A,R):
    A=A[B]-A[B].mean(0);R=R[B]-R[B].mean(0);u,s,v=np.linalg.svd(A.T@R);d=np.sign(np.linalg.det(u@v));s[-1]*=d
    return float(np.sqrt(max(0,((A**2).sum()+(R**2).sum()-2*s.sum())/len(B))))
gd=os.path.join(W,"gdiag8"); ref=rd(open(os.path.join(gd,"helix_helix8_s5","xtbopt.xyz")).read().split("\n")); refs=[ref,ref*[1,1,-1]]
def cv(X):
    d=[np.linalg.norm(X[ring[i]]-X[ring[i+6]]) for i in range(6)]; c=(Z[:,None]*X).sum(0)/Z.sum()
    return dict(n=sum(1 for k in fs.contacts(X,bb,12) if k[1]-k[0]==6),d6=float(np.mean(d)),rg=float(np.sqrt((Z*((X-c)**2).sum(1)).sum()/Z.sum())),rmsd=min(rmsd(X,r) for r in refs))
hel=[];
for f in sorted(glob.glob(W+"/helix8/s*/xtbopt.xyz")+glob.glob(W+"/fold8b/*/*/xtbopt.xyz")+glob.glob(gd+"/helix*/xtbopt.xyz")):
    L=open(f).read().split("\n")
    if int(L[0])==nat:
        c=cv(rd(L)); c["src"]=f[len(W)+1:]; hel.append(c)
H=[c for c in hel if c["n"]>=5]; M=[]
for f in glob.glob(os.path.join(pp.HERE,"ck8","mPE_*","opt_*.xyz.gz")):
    L=gzip.open(f,"rt").read().split("\n")
    for i in range(0,len(L)-nat,nat+2):
        if L[i].strip(): M.append(cv(rd(L[i:i+nat+2])))
out=dict(n_helix=len(H),n_mtd=len(M))
for k in ("n","d6","rg","rmsd"):
    h=np.array([c[k] for c in H]);u=np.array([c[k] for c in M]); g=(h[:,None]<u).mean()+.5*(h[:,None]==u).mean()
    out[k]=dict(helix=[round(float(x),2) for x in (h.min(),np.median(h),h.max())],mtd=[round(float(x),2) for x in (u.min(),np.median(u),u.max())],auc=round(float(max(g,1-g)),3)); print(k,out[k])
print(out["n_helix"],out["n_mtd"]); json.dump(out,open(os.path.join(pp.HERE,"cv8.json"),"w"),indent=1)
