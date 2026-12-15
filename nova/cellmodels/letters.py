"""A4 fix: find carrier letters with matched solvation (within ~RT) but different metal-donor character.
Capped side groups; GFN2 geometry; B3LYP/def2-SVP SMD in each solvent (descriptors as cryo5/common.py SMD).
Resumable: one JSON per molecule in letters/. Usage: python letters.py"""
import os, json, subprocess, numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
XTB = "/tmp/claude-0/s/494505667444/scratchpad/tools/xtb-dist/bin/xtb"; HART = 2625.4996
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "letters"); os.makedirs(OUT, exist_ok=True)
SMD = {"N2_77K": [1.198, 1.198, 0, 0, 12.90, 1.433, 0, 0], "CH4_111K": [1.29, 1.29, 0, 0, 18.78, 1.676, 0, 0],
       "C2H6_184K": [1.33, 1.33, 0, 0, 23.43, 1.77, 0, 0], "CO2_250K": [1.27, 1.27, 0, 0.10, 13.0, 1.61, 0, 0],
       "S8_400K": [1.87, 1.87, 0, 0, 86.4, 3.5, 0, 0], "NH3_240K": [1.325, 1.325, 0.14, 0.62, 49.05, 22.4, 0, 0]}
CAND = {  # name: (SMILES, donor type)
 "Me2S thioether": ("CSC", "soft S"), "Me2O ether": ("COC", "hard O"), "Me3N amine": ("CN(C)C", "N sigma"),
 "Me3P phosphine": ("CP(C)C", "soft P"), "MeNC isonitrile": ("C[N+]#[C-]", "soft C"), "MeSCN thiocyanate": ("CSC#N", "N/S"),
 "pyridine": ("c1ccncc1", "N aromatic"), "N-Me-imidazole": ("Cn1ccnc1", "N aromatic"), "thiazole": ("c1cscn1", "N/S aromatic"),
 "oxazole": ("c1cocn1", "N aromatic weak"), "thiophene": ("c1ccsc1", "soft pi"), "furan": ("c1ccoc1", "weak O"),
 "acetone": ("CC(C)=O", "O carbonyl"), "Me2SO sulfoxide": ("CS(C)=O", "O/S"), "MeCN nitrile": ("CC#N", "N nitrile"),
 "MeSSMe disulfide": ("CSSC", "soft S"), "Me2Se selenoether": ("C[Se]C", "soft Se"), "tBu (none)": ("CC(C)(C)C", "none"),
 "Me3B borane (Lewis acid)": ("CB(C)C", "acceptor"), "Me2NCN cyanamide": ("CN(C)C#N", "N nitrile"),
 "Me3As arsine": ("C[As](C)C", "soft As"), "Et2S thioether2": ("CCSCC", "soft S"), "THT tetrahydrothiophene": ("C1CCSC1", "soft S"),
 "Et2O ether2": ("CCOCC", "hard O"), "THF": ("C1CCOC1", "hard O"), "Et3N amine2": ("CCN(CC)CC", "N sigma"),
 "quinuclidine": ("C1CN2CCC1CC2", "N sigma"), "Me2NEt amine3": ("CCN(C)C", "N sigma"), "MeOtBu ether3": ("COC(C)(C)C", "hard O"),
 "cyclopentyl (none)": ("C1CCCC1", "none"), "neopentane2 (none)": ("CCC(C)(C)C", "none"), "Me2PEt phosphine2": ("CCP(C)C", "soft P"),
}
def geom(smi, wd):
    m = Chem.AddHs(Chem.MolFromSmiles(smi)); AllChem.EmbedMolecule(m, randomSeed=7)
    s = [a.GetSymbol() for a in m.GetAtoms()]; X = m.GetConformer().GetPositions(); os.makedirs(wd, exist_ok=True)
    open(f"{wd}/s.xyz", "w").write(f"{len(s)}\n\n" + "".join(f"{a} {x:.5f} {y:.5f} {z:.5f}\n" for a, (x, y, z) in zip(s, X)))
    subprocess.run(f"{XTB} s.xyz --gfn 2 --opt > o.log 2>&1", shell=True, cwd=wd, env=dict(os.environ, OMP_NUM_THREADS="1"))
    L = open(f"{wd}/xtbopt.xyz").read().split("\n")[2:2 + len(s)]
    return s, [[float(v) for v in l.split()[1:4]] for l in L], Chem.GetFormalCharge(m)
def run(name):
    fn = f"{OUT}/{name.split()[0]}.json"
    if os.path.exists(fn): return
    from pyscf import gto, dft, lib
    lib.num_threads(1)
    smi, kind = CAND[name]; s, X, q = geom(smi, f"{OUT}/w_{name.split()[0]}")
    mol = gto.M(atom=list(zip(s, X)), basis="def2-svp", charge=q, verbose=0, max_memory=1500)
    g = dft.RKS(mol, xc="b3lyp").density_fit(); eg = g.kernel(); dm = g.make_rdm1(); d = dict(name=name, smiles=smi, donor=kind, dG={})
    for sv, desc in SMD.items():
        m2 = dft.RKS(mol, xc="b3lyp").density_fit().SMD(); m2.with_solvent.solvent_descriptors = desc
        d["dG"][sv] = (m2.kernel(dm0=dm) - eg) * HART
    json.dump(d, open(fn, "w"), indent=1); print(name, {k: round(v, 1) for k, v in d["dG"].items()}, flush=True)
if __name__ == "__main__":
    for n in CAND:
        if os.path.exists(f"{OUT}/{n.split()[0]}.json"): continue
        try: os.mkdir(f"{OUT}/claim_{n.split()[0]}")
        except FileExistsError: continue
        try: run(n)
        except Exception as ex: print(n, "FAILED", repr(ex), flush=True)
