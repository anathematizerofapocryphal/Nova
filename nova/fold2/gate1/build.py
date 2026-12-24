"""Gate 1 systems: mPE 12-mer (start: helix helix8_s5, GFN-FF vtight) in acetonitrile or chloroform. GAFF2, RESP charges from the capped repeat
unit (gate0/resp8.py), ring-twist term from gate0/twist_fix.json, acetonitrile GAFF2+RESP, chloroform = AmberTools model.
usage: build.py acn|chcl3 SCRATCH helix.xyz  -> SCRATCH/g1/<solvent>/{sys.top,sys.gro}, h-mass 3.024"""
import sys,os,json,subprocess,numpy as np,parmed as pmd
from rdkit import Chem
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H+"/../gate0"); import resp8
from parmed.tools import HMassRepartition
sol,S,xyz=sys.argv[1:4]; d=f"{S}/g1/{sol}"; os.makedirs(d,exist_ok=True); os.chdir(d); sh=lambda c:subprocess.run(c,shell=True,check=True,stdout=open("log","a"),stderr=subprocess.STDOUT)
m=Chem.SDMolSupplier(S+"/mm/mPE.sdf",removeHs=False)[0]; X=np.array([[float(v) for v in l.split()[1:4]] for l in open(xyz).read().split("\n")[2:2+m.GetNumAtoms()]]); el=[l.split()[0] for l in open(xyz).read().split("\n")[2:2+m.GetNumAtoms()]]
assert el==[a.GetSymbol() for a in m.GetAtoms()]
for b in m.GetBonds(): assert np.linalg.norm(X[b.GetBeginAtomIdx()]-X[b.GetEndAtomIdx()])<1.7
# charges: unit core -> each ring; all alkyne carbons share one charge
um,us,uq,_=resp8.fit("unit"); pat=Chem.MolFromSmarts("c1c(C(=O)OCCOC)cc(C#C)cc1C#C"); pt2=Chem.MolFromSmarts("c1c(C(=O)OCCOC)cccc1")
uc=um.GetSubstructMatch(pat); alk=[a.GetIdx() for a in um.GetAtoms() if a.GetHybridization()==Chem.HybridizationType.SP]; qa=float(np.mean(uq[alk]))
hq=lambda mol,q,i:[b.GetIdx() for b in mol.GetAtomWithIdx(i).GetNeighbors() if b.GetSymbol()=="H"]
core=um.GetSubstructMatch(pt2); info={}
def pos(mol,c):  # role of each core atom: by order in pt2, ring atoms symmetrised by distance to the ester carbon
    return c
# symmetric roles: ring atoms 0/9.. ortho pair, meta pair, para; ester + chain unique
r=Chem.GetSymmSSSR; roles=["o","i","C","Od","Os","C1","C2","O2","C3","o","m","p","m"]
Q={}; QH={}
for i,ro in zip(core,roles): Q.setdefault(ro,[]).append(uq[i]); [QH.setdefault(ro,[]).append(uq[h]) for h in hq(um,uq,i)]
Q={k:float(np.mean(v)) for k,v in Q.items()}; QH={k:float(np.mean(v)) for k,v in QH.items()}
q=np.full(m.GetNumAtoms(),np.nan); seen=set(); ring_of=[]
for c in m.GetSubstructMatches(pt2):
    if c[1] in seen: continue
    seen.add(c[1]); ring_of.append(c)
    for i,ro in zip(c,roles):
        q[i]=Q[ro]; hs=hq(m,q,i)
        for h in hs: q[h]=QH.get(ro,np.nan)
        if ro=="m" and hs: q[hs[0]]=.13; q[i]=Q[ro]-.13          # chain-end ring position without an alkyne
for a in m.GetAtoms():
    if a.GetHybridization()==Chem.HybridizationType.SP:
        q[a.GetIdx()]=qa; hs=hq(m,q,a.GetIdx())
        if hs: q[hs[0]]=.20; q[a.GetIdx()]=qa-.20
assert len(ring_of)==12 and not np.isnan(q).any(),(len(ring_of),np.isnan(q).sum()); print("charge sum before spreading",round(q.sum(),5)); assert abs(q.sum())<.05; q-=q.sum()/len(q)
s=pmd.load_file(S+"/mm/p_mPE/m.mol2",structure=True); assert [a.element_name for a in s.atoms]==el
for a,c,x in zip(s.atoms,q,X): a.charge=float(c); a.xx,a.xy,a.xz=x
s.residues[0].name="MPE"; s.save("mpe.mol2",overwrite=True); s.save("mpe.pdb",overwrite=True)
L=60.; vol=L**3-float(m.GetNumAtoms())*8.
if sol=="acn": src=S+"/g0/acn/a.mol2"; n=int(.7546*vol/41.05*.60221); rn="ACN"; lib=f"loadamberparams {S}/g0/acn/a.frcmod\nACN=loadmol2 acn.mol2\n"
else: src=None; n=int(1.4675*vol/119.38*.60221); rn="CL3"; lib="loadamberparams frcmod.chcl3\nloadamberprep chcl3.in\nset CL3 head null\nset CL3 tail null\n"
if sol=="acn":  # residue must NOT be called SOL: ParmEd's HMassRepartition skips anything named like water
    open("acn.mol2","w").write(open(src).read().replace("SOL","ACN")); pmd.load_file("acn.mol2",structure=True).save("sol.pdb",overwrite=True)
else:
    open("t.in","w").write("source leaprc.gaff2\n"+lib+"savepdb CL3 sol.pdb\nquit\n"); sh("tleap -f t.in")
open("p.inp","w").write(f"tolerance 2.0\nfiletype pdb\noutput box.pdb\nseed 1\nstructure mpe.pdb\n number 1\n center\n fixed {L/2} {L/2} {L/2} 0. 0. 0.\nend structure\nstructure sol.pdb\n number {n}\n inside box 1. 1. 1. {L-1} {L-1} {L-1}\nend structure\n"); sh("packmol < p.inp")
open("l.in","w").write(f"source leaprc.gaff2\nloadamberparams {S}/mm/p_mPE/m.frcmod\n{lib}MPE=loadmol2 mpe.mol2\nb=loadpdb box.pdb\nset b box {{{L} {L} {L}}}\nsaveamberparm b b.prmtop b.inpcrd\nquit\n"); sh("tleap -f l.in")
b=pmd.load_file("b.prmtop","b.inpcrd"); HMassRepartition(b,3.024).execute(); assert all(abs(a.mass-3.024)<1e-3 for a in b.atoms if a.atomic_number==1),"light hydrogens left"; b.save("sys.top",overwrite=True); b.save("sys.gro",overwrite=True)
# ring-twist term: k*(1-cos 2phi) = 2k sin^2 on the 4 ortho-ipso-ipso-ortho dihedrals per link -> k = A/8
A=json.load(open(H+"/../gate0/twist_fix.json"))["A_kJ"]; T=[]; seen=set()
for i,_,_,j in m.GetSubstructMatches(Chem.MolFromSmarts("cC#Cc")):
    if (min(i,j),max(i,j)) in seen: continue
    seen.add((min(i,j),max(i,j))); o=lambda k:[x.GetIdx() for x in m.GetAtomWithIdx(k).GetNeighbors() if x.GetIsAromatic()]
    T+=[f"{a+1:6d} {i+1:6d} {j+1:6d} {c+1:6d}  9  180.0  {A/8:.5f}  2" for a in o(i) for c in o(j)]
assert len(seen)==11 and len(T)==44
t=open("sys.top").read(); k=t.index("[ dihedrals ]"); open("sys.top","w").write(t[:k]+"[ dihedrals ]\n; ring-twist correction (gate0/twist_fix.json)\n"+"\n".join(T)+"\n\n"+t[k:])
print(sol,n,"solvent molecules,",len(b.atoms),"atoms, net charge",round(sum(a.charge for a in b.atoms),4),"alkyne q",round(qa,3),{k:round(v,3) for k,v in Q.items()})
