"""Gate 0 items (b) and (c): GAFF2 + RESP against qm.jsonl. Torsions: each QM geometry relaxed in the force field with the scan dihedral
held (energy without the restraint). Dimers: same rigid geometries. usage: mm.py SCRATCH [frcmod-suffix]. Writes gate0<suffix>.json."""
import os,sys,json,subprocess,numpy as np,openmm as mm,openmm.app as app,openmm.unit as u
from rdkit import Chem; from rdkit.Chem import AllChem
import resp8
H=resp8.H; S=sys.argv[1]; SUF=sys.argv[2] if len(sys.argv)>2 else ""
Q=[json.loads(l) for l in open(H+"/qm.jsonl")]; KJ=u.kilojoule_per_mole; HA=2625.4996
def build(n):
    d=os.path.join(S,"mm_"+n+SUF); os.makedirs(d,exist_ok=True); m,s,q,e=resp8.fit(n); AllChem.EmbedMolecule(m,randomSeed=1); np.savetxt(d+"/q.dat",q); Chem.MolToMolFile(m,d+"/m.sdf")
    sh=lambda c:subprocess.run(c,shell=True,cwd=d,check=True,stdout=open(d+"/log","a"),stderr=subprocess.STDOUT)
    sh("antechamber -i m.sdf -fi mdl -o a.mol2 -fo mol2 -at gaff2 -c rc -cf q.dat -rn MOL -pf y -dr no"); sh("parmchk2 -i a.mol2 -f mol2 -o a.frcmod -s gaff2")
    x=H+f"/fix{SUF}_{n}.frcmod"; extra=f"loadamberparams {x}\n" if SUF and os.path.exists(x) else ""
    open(d+"/l.in","w").write(f"source leaprc.gaff2\nloadamberparams a.frcmod\n{extra}M=loadmol2 a.mol2\nsaveamberparm M m.prmtop m.inpcrd\nD=combine {{M M}}\nsaveamberparm D d.prmtop d.inpcrd\nquit\n"); sh("tleap -f l.in")
    return d,s
def ctx(p,q=None,th=None):
    t=app.AmberPrmtopFile(p); sy=t.createSystem(nonbondedMethod=app.NoCutoff,constraints=None)
    if q:
        f=mm.CustomTorsionForce("5000*(1-cos(theta-t0))"); f.addPerTorsionParameter("t0"); f.addTorsion(*q,[np.radians(th)]); f.setForceGroup(9); sy.addForce(f)
    return mm.Context(sy,mm.VerletIntegrator(.001),mm.Platform.getPlatformByName("Reference"))
def en(c,X): c.setPositions(np.array(X)*.1); return c.getState(getEnergy=True,groups=~(1<<9)).getPotentialEnergy().value_in_unit(KJ)
out={}
for n in ("mb","dpa"):
    R=sorted([(float(r["item"].split(":")[2]),r) for r in Q if r["item"].startswith(f"tor:{n}:")],key=lambda x:x[0])
    if len(R)<2 or not any(r["item"]=="resp:"+n for r in Q): continue
    d,s=build(n); eq=np.array([r["E"] for _,r in R])*HA; em=[]
    for th,r in R:
        c=ctx(d+"/m.prmtop",r["q"],th); c.setPositions(np.array(r["X"])*.1); mm.LocalEnergyMinimizer.minimize(c,1e-3,0); em.append(en(c,c.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(u.angstrom)))
    em=np.array(em); a,b=eq-eq.min(),em-em.min(); w=(a-a.mean())-(b-b.mean())
    out["tor_"+n]=dict(deg=[t for t,_ in R],qm=a.round(2).tolist(),mm=b.round(2).tolist(),rmse=round(float(np.sqrt((w**2).mean())),2),n=len(R)); print("torsion",n,out["tor_"+n],flush=True)
def well(z,e):
    i=int(np.argmin(e)); 
    if 0<i<len(z)-1: p=np.polyfit(z[i-1:i+2],e[i-1:i+2],2); x=-p[1]/2/p[0]; return float(np.polyval(p,x)),float(x)
    return float(e[i]),float(z[i])
for o in ("pd","ap"):
    R=sorted([(float(r["item"].split(":")[2]),r) for r in Q if r["item"].startswith(f"dim:{o}:")],key=lambda x:x[0])
    if not R: continue
    d,s=build("mb"); c1,c2=ctx(d+"/m.prmtop"),ctx(d+"/d.prmtop"); z=np.array([t for t,_ in R]); eq=np.array([r["Eint_kJ"] for _,r in R]); em=np.array([en(c2,r["XA"]+r["XB"])-en(c1,r["XA"])-en(c1,r["XB"]) for _,r in R])
    a,b=well(z,eq),well(z,em); out["dim_"+o]=dict(z=z.tolist(),qm=eq.round(2).tolist(),mm=em.round(2).tolist(),qm_well=[round(x,2) for x in a],mm_well=[round(x,2) for x in b],depth_err_pct=round(100*(b[0]/a[0]-1),1),dist_err=round(b[1]-a[1],2),n=len(R)); print("dimer",o,out["dim_"+o],flush=True)
json.dump(out,open(H+f"/gate0{SUF}.json","w"),indent=1)
