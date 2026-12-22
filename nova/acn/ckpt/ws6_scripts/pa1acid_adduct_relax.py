import sys,os; sys.path.insert(0,os.getcwd()); import ts_opt as T, barrier as B; from rdkit import Chem
v=sys.argv[1]; n="amm_PA1_NH4_step1"; B.CHARGE=1; w=os.getcwd()+"/w_"+v; os.makedirs(w,exist_ok=True); nu,el,kind,sh=B.REACTIONS[n]
if "s" in v: B.SOLV=" --alpb acetonitrile"
if "h" in v:
    b0=B.build
    def build(nu,el,kind,sh):
        r,p,ab,form,brk=b0(nu,el,kind,sh); p=Chem.RWMol(p)
        O=next(a.GetIdx() for a in p.GetAtoms() if a.GetFormalCharge()==-1); N=[a.GetIdx() for a in r.GetAtoms() if a.GetFormalCharge()==1][0]
        H=[x.GetIdx() for x in r.GetAtomWithIdx(N).GetNeighbors()][0]
        p.RemoveBond(N,H); p.AddBond(O,H,Chem.BondType.SINGLE); p.GetAtomWithIdx(O).SetFormalCharge(0); p.GetAtomWithIdx(N).SetFormalCharge(0)
        return r,p.GetMol(),ab,form+[(H,O,1.0)],[(N,H)]
    B.build=build
    s=open("ts_opt.py").read()
_ss=T.soft_scan
import inspect; src=inspect.getsource(_ss)
if "h" in v:   # keep both forming pairs: the acid gives its proton in this step
    a='if sh in (2, 3, 4) and not kind.startswith("sn2:")'; assert a in src; src=src.replace(a,'if False'); 
src=src.replace('k = int(np.argmax(scan));','print("scan kcal",[round((e-scan[0])*627.5,1) for e in scan],flush=True); k = int(np.argmax(scan));'); exec(src,T.__dict__)
try: pass
except Exception: pass
import numpy as np
r=B.REACTIONS[n]; bd=B.build(*r)[3]; D=lambda X:[round(float(np.linalg.norm(X[i]-X[j])),2) for i,j,_ in bd]
for solv in (" --alpb acetonitrile",""):
  B.SOLV=solv
  for k in (17,18,19,20):
    p=f"{w}/fr{k}"; os.makedirs(p,exist_ok=True); sy,X,_=B.read_xyz(f"{w}/s{k}.xtbopt.xyz"); B.write_xyz(p+"/a.xyz",sy,X); B.xtb(f"a.xyz --opt tight{solv} --namespace a",p); _,Y,_=B.read_xyz(p+"/a.xtbopt.xyz")
    e=lambda f:float(__import__("re").findall(r"TOTAL ENERGY\s+(-?\d+\.\d+)",B.xtb(f"{f} --sp{solv} --namespace e",p))[-1])
    B.write_xyz(p+"/r.xyz",sy,B.read_xyz(f"{w}/s0.xtbopt.xyz")[1]); print("solvent" if solv else "gas",k,"start",D(X),"-> relaxed P-N, O-H",D(Y),"E vs start complex %.1f kcal"%((e("a.xtbopt.xyz")-e("r.xyz"))*627.5),flush=True)
