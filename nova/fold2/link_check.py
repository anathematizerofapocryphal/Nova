"""Which screen candidates contain the feature C6 found fatal (sp3 carbon bonded to N and to O/N/S)? Real L=12 repeat units from foldscreen."""
import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import ctrl; from run import seqs; from rdkit import Chem
fs=ctrl.fs; P=Chem.MolFromSmarts("[CX4;!$(C(=*))]([#7])[#7,#8,#16]")
for f in ("aminoborane","mixPA_BN_one","phosphoramidate","thiazyl_phos"):
    bbn=sdn=0; bbC=set()
    for q in seqs(f,12)[:8]:
        m,bb,_=fs.build(f,q); B={a for _,a in bb}; core=set(B)
        # full backbone path = shortest path between first and last backbone atoms
        path=set(Chem.GetShortestPath(m,bb[0][1],bb[-1][1])); 
        for h in {x[0] for x in m.GetSubstructMatches(P)}:
            if h in path: bbn+=1
            else: sdn+=1; bbC.add("".join(sorted(n.GetSymbol() for n in m.GetAtomWithIdx(h).GetNeighbors())))
        nc=sum(m.GetAtomWithIdx(i).GetSymbol()=="C" for i in path)
    print(f"{f:16s} backbone carbons per chain {nc:2d}; N-C-(N/O/S) carbons per chain: in backbone {bbn/8:.1f}, in side groups {sdn/8:.1f} {bbC or ''}")
