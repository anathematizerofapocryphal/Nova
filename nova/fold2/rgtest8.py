"""Container 8 (22 Dec): can xtb's $constrain bias Rg exactly? Restraints with target 0 on all 66 ring-ring pairs should give
k*sum(r^2) = k*N^2*Rg^2 over the N=12 ring atoms. Also checks the harmonic form at a non-zero target, and ALPB chloroform."""
import os,sys,glob,shutil,numpy as np
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import ctrl,pipe2 as pp
fs=pp.fs;W=pp.WORK.replace("f2work2","f2work8");S=sys.argv[1];m,bb,_=fs.build("mPE","t"*12);nat=m.GetNumAtoms();A=[a for r,a in bb[::3]];B0=0.52917721
def E(x,tag,inp=None,sol="acetonitrile"):
    d=os.path.join(S,tag);shutil.rmtree(d,ignore_errors=True);os.makedirs(d);shutil.copy(x,d+"/c.xyz");c=[pp.XTB,"c.xyz","--gfnff","--alpb",sol,"--sp"]
    if inp: open(d+"/i.inp","w").write(inp);c+=["--input","i.inp"]
    pp.sh(c,d,"l.log");L=[l for l in open(d+"/l.log") if "TOTAL ENERGY" in l];return float(L[-1].split()[3]) if L else None
R={}
for n in ("helix_helix8_s5","mtd_0"):
    x=os.path.join(W,"gdiag8",n,"xtbopt.xyz");X=np.array([[float(v) for v in l.split()[1:4]] for l in open(x).read().split("\n")[2:2+nat]])
    P=[(i,j) for k,i in enumerate(A) for j in A[k+1:]];r=np.array([np.linalg.norm(X[i]-X[j]) for i,j in P])/B0
    e0=E(x,n+"0"); R[n]=[e0,E(x,n+"cl",sol="chcl3")]
    rg2=((X[A]-X[A].mean(0))**2).sum()/len(A)/B0**2; print(n,"identity sum r2 / N^2 Rg2 =",round((r**2).sum()/(144*rg2),6))
    for t in (0.0,10.0):
        k=1e-5;i="$constrain\n force constant=%g\n"%k+"".join(f" distance: {a+1}, {b+1}, {t}\n" for a,b in P)+"$end\n"
        e=E(x,f"{n}k{t:.0f}",i);q=k*((r-t/B0)**2).sum();print(n,"target",t,"A: xtb bias",None if e is None else round(e-e0,6),"k*sum(r-r0)^2",round(q,6))
print("helix - MTD minimum, kJ/mol (acetonitrile geometries, single points): acetonitrile",round((R["helix_helix8_s5"][0]-R["mtd_0"][0])*2625.5,1),"chloroform",round((R["helix_helix8_s5"][1]-R["mtd_0"][1])*2625.5,1))
