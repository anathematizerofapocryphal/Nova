"""Gate 0 QM references (Psi4). Resumable: every finished item is one line in qm.jsonl.
usage: qm.py THREADS item [item...]   items: resp:<mol>  tor:<mol>:<deg>  dim:<pd|ap>:<z>  mono (methyl benzoate geometry)
Run order: resp and mono first; dim needs mono."""
import sys,os,json,time,fcntl,numpy as np,psi4
from rdkit import Chem
from rdkit.Chem import AllChem
H=os.path.dirname(os.path.abspath(__file__)); J=H+"/qm.jsonl"; A0=0.52917721
SMI=dict(acn="CC#N",chcl3="ClC(Cl)Cl",mb="COC(=O)c1ccccc1",dpa="c1ccccc1C#Cc1ccccc1",unit="c1ccccc1C#Cc1cc(C(=O)OCCOC)cc(C#Cc2ccccc2)c1")
def mol(n):
    m=Chem.AddHs(Chem.MolFromSmiles(SMI[n])); AllChem.EmbedMolecule(m,randomSeed=1); AllChem.MMFFOptimizeMolecule(m,maxIters=2000); return m,[a.GetSymbol() for a in m.GetAtoms()],m.GetConformer().GetPositions()
def geo(s,X,sym="c1"): return "\n".join("%s %.8f %.8f %.8f"%(a,*x) for a,x in zip(s,X))
def P(g,extra=""): return psi4.geometry("0 1\n"+g+"\nunits angstrom\nsymmetry c1\nno_reorient\nno_com\n"+extra)
def done(): return {json.loads(l)["item"]:json.loads(l) for l in open(J)} if os.path.exists(J) else {}
def save(r):
    with open(J,"a") as f: fcntl.flock(f,2); f.write(json.dumps(r)+"\n")
def shells(s,X):
    R=dict(H=1.2,C=1.5,N=1.5,O=1.4,Cl=1.75); G=[]
    for k in (1.4,1.6,1.8,2.0):
        for i,a in enumerate(s):
            r=k*R[a]; n=max(12,int(4*np.pi*r*r)); t=np.arange(n)+.5; ph=np.arccos(1-2*t/n); th=np.pi*(1+5**.5)*t
            p=X[i]+r*np.c_[np.cos(th)*np.sin(ph),np.sin(th)*np.sin(ph),np.cos(ph)]; D=np.linalg.norm(p[:,None]-X[None],axis=2)
            G.append(p[(D>=k*np.array([R[b] for b in s])-1e-6).all(1)])
    return np.concatenate(G)
def opt(g,frozen=None):
    psi4.core.clean_options(); psi4.set_options({"scf_type":"df","geom_maxiter":80,"g_convergence":"gau_loose"})
    if frozen: psi4.set_options({"optking__ranged_dihedral":frozen})
    m=P(g); psi4.optimize("b3lyp-d3bj/def2-svp",molecule=m); X=m.geometry().np*A0; psi4.core.clean(); return X
def run(it):
    k,*a=it.split(":"); t=time.time(); D=done(); r=dict(item=it)
    if it=="mono":
        m,s,X=mol("mb"); r.update(s=s,X=opt(geo(s,X)).tolist())
    elif k=="resp":
        m,s,X=mol(a[0]); X=opt(geo(s,X)); G=shells(s,X); os.makedirs(H+"/tmp_"+a[0],exist_ok=True); os.chdir(H+"/tmp_"+a[0]); np.savetxt("grid.dat",G,fmt="%16.10f")
        M=P(geo(s,X)); psi4.set_options({"scf_type":"df"}); e,w=psi4.energy("hf/6-31g*",molecule=M,return_wfn=True); psi4.oeprop(w,"GRID_ESP"); V=np.loadtxt("grid_esp.dat"); os.chdir(H)
        r.update(s=s,X=X.tolist(),smi=SMI[a[0]]); np.savez_compressed(H+f"/esp_{a[0]}.npz",G=G,V=V,X=X)
    elif k=="tor":
        n,deg=a[0],float(a[1]); m,s,X=mol(n); c=m.GetConformer()
        q=m.GetSubstructMatch(Chem.MolFromSmarts("O=C-c:c")) if n=="mb" else None
        if n=="mb": AllChem.SetDihedralDeg(c,*q,deg)
        else:
            z=m.GetSubstructMatch(Chem.MolFromSmarts("c:c-C#C-c:c")); q=(z[0],z[1],z[4],z[5]); from rdkit.Chem import rdMolTransforms as T
            # rotate the second ring about the axis so the ortho-ipso-ipso-ortho dihedral equals deg
            f=Chem.GetMolFrags(Chem.FragmentOnBonds(m,[m.GetBondBetweenAtoms(z[3],z[4]).GetIdx()],addDummies=False)); mv=[x for x in f if z[5] in x][0]
            X=c.GetPositions(); ax=X[z[4]]-X[z[1]]; ax/=np.linalg.norm(ax); th=np.radians(deg-T.GetDihedralDeg(c,*q)); K=np.array([[0,-ax[2],ax[1]],[ax[2],0,-ax[0]],[-ax[1],ax[0],0]]); Ro=np.eye(3)+np.sin(th)*K+(1-np.cos(th))*K@K
            for i in mv: X[i]=X[z[4]]+Ro@(X[i]-X[z[4]])
            for i in range(len(X)): c.SetAtomPosition(i,X[i].tolist())
        X=c.GetPositions(); X=opt(geo(s,X),"%d %d %d %d %.1f %.1f"%(*[i+1 for i in q],deg-.2,deg+.2)); psi4.core.clean_options(); psi4.set_options({"scf_type":"df"})
        r.update(s=s,X=X.tolist(),q=[int(i) for i in q],E=psi4.energy("b3lyp-d3bj/def2-tzvp",molecule=P(geo(s,X))))
    elif k in("dim","sapt","wb"):
        z=float(a[1]); d=D["mono"]; s=d["s"]; X=np.array(d["X"]); m,_,_=mol("mb"); ring=list(m.GetSubstructMatch(Chem.MolFromSmarts("c1ccccc1"))); X-=X[ring].mean(0)
        nrm=np.linalg.svd(X[ring])[2][2]; ip=[i for i in ring if m.GetAtomWithIdx(i).GetDegree()==3 and any(b.GetSymbol()=="C" and not b.GetIsAromatic() for b in m.GetAtomWithIdx(i).GetNeighbors())][0]; x=X[ip]/np.linalg.norm(X[ip]); x-=nrm*(x@nrm); x/=np.linalg.norm(x); X=X@np.c_[x,np.cross(nrm,x),nrm]
        Y=X*[-1,-1,1] if a[0]=="ap" else X.copy(); Y=Y+[0,1.6,z]
        M=P(geo(s,X)+"\n--\n0 1\n"+geo(s,Y)); psi4.set_options({"scf_type":"df"})
        e=psi4.energy("sapt0/jun-cc-pvdz",molecule=M) if k=="sapt" else psi4.energy(("wb97m-v" if k=="wb" else "b3lyp-d3bj")+"/def2-tzvp",bsse_type="cp",molecule=M)
        r.update(s=s,XA=X.tolist(),XB=Y.tolist(),Eint_kJ=e*2625.4996)
    r["min"]=round((time.time()-t)/60,1); save(r); print(time.strftime("%H:%M"),it,r["min"],"min",r.get("Eint_kJ",""),flush=True)
if __name__=="__main__":
    psi4.set_num_threads(int(sys.argv[1])); psi4.set_memory("5 GB"); psi4.core.set_output_file(H+f"/tmp_{os.getpid()}.out")
    for it in sys.argv[2:]:
        if it in done(): continue
        try: run(it)
        except Exception as e: print("FAILED",it,repr(e)[:300],flush=True); os.chdir(H)
        psi4.core.clean(); psi4.core.clean_options()
