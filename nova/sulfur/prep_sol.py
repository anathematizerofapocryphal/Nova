"""Make sol_<name>.xyz for s8md.py from a SMILES: RDKit embed + GFN2/ALPB(CS2) optimisation. Usage: python prep_sol.py NAME"""
import os, sys, subprocess
from rdkit import Chem
from rdkit.Chem import AllChem
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "c5"))
HERE = os.path.dirname(os.path.abspath(__file__)); XTB = "/tmp/claude-0/s/494505667444/scratchpad/tools/xtb-dist/bin/xtb"
R = ["COC(C)(C)C", "CN(C)C", "CSC#N", "CC(C)C"]      # the S8-compatible letter set (run_s.py)
SOL = {"P1let": "C" + "".join(f"COP(=O)({r})N" for r in R) + "C"}   # phosphoramidate 4-mer with the S8 letters
name = sys.argv[1]; out = os.path.join(HERE, f"sol_{name}.xyz")
if not os.path.exists(out):
    m = Chem.AddHs(Chem.MolFromSmiles(SOL[name])); ps = AllChem.ETKDGv3(); ps.randomSeed = 3
    assert AllChem.EmbedMolecule(m, ps) == 0; AllChem.MMFFOptimizeMolecule(m, maxIters=2000)
    wd = os.path.join(HERE, "ckpt_prep", name); os.makedirs(wd, exist_ok=True); Chem.MolToXYZFile(m, os.path.join(wd, "in.xyz"))
    subprocess.run(f"ulimit -s unlimited; {XTB} in.xyz --gfn 2 --alpb cs2 --opt > xtb.out 2>&1", shell=True, cwd=wd, check=True)
    os.replace(os.path.join(wd, "xtbopt.xyz"), out)
print(open(out).readline().strip(), "atoms")
