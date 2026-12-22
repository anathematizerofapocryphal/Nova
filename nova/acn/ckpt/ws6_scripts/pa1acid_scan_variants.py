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
try: r=T.soft_scan(n,w,tries=1); print("OK max at",r[2], "kcal",round((r[3][r[2]]-r[3][0])*627.5,1))
except Exception as e: print("FAIL",str(e)[:300])
