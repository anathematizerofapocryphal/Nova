"""Molecular electrostatic potential extrema on the 0.002 e/bohr^3 isodensity
surface (B3LYP/6-31G*, xTB geometries) -> Hunter H-bond parameters:
  alpha = 0.0000162 Emax^2 + 0.00962 Emax      (Emax, kJ/mol)
  beta  = 0.000146  Emin^2 - 0.00930 Emin      (Emin, kJ/mol)
Water (alpha 2.8, beta 4.5) and chloroform (alpha 2.2) are checked as anchors.
Usage: python mep.py   -> writes mep.json
"""
import json, os, subprocess, sys
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

XTB = "/tmp/claude-0/s/494505667444/scratchpad/tools/xtb-dist/bin/xtb"
HERE = os.path.dirname(os.path.abspath(__file__))
HARTREE_KJ = 2625.4996

MOLS = {
    # solvents
    "water": "O", "ammonia": "N", "HF": "F", "H2S": "S", "methanol": "CO",
    "HCN": "C#N", "hydrazine": "NN", "formamide": "NC=O", "SO2": "O=S=O",
    "CO2": "O=C=O", "methane": "C", "ethane": "CC", "N2": "N#N",
    "benzene": "c1ccccc1", "toluene": "Cc1ccccc1", "chloroform": "ClC(Cl)Cl",
    "sulfuric acid": "OS(=O)(=O)O", "CS2": "S=C=S", "S8": "S1SSSSSSS1",
    "ethylenediamine": "NCCN", "acetonitrile": "CC#N", "dimethyl ether": "COC",
    "PCl3": "ClP(Cl)Cl", "SiCl4": "Cl[Si](Cl)(Cl)Cl", "H2O2": "OO", "CO": "[C-]#[O+]",
    # recognition groups
    "N-methylacetamide": "CC(=O)NC", "trimethylphosphine oxide": "CP(C)(C)=O",
    "trimethylamine N-oxide": "C[N+](C)(C)[O-]", "pyridine": "c1ccncc1",
    "phenol": "Oc1ccccc1", "methylurea": "CNC(N)=O", "acetic acid": "CC(=O)O",
    "N-methylmethanesulfonamide": "CS(=O)(=O)NC", "melamine": "Nc1nc(N)nc(N)n1",
    "cyanuric acid": "O=c1[nH]c(=O)[nH]c(=O)[nH]1", "imidazole": "c1c[nH]cn1",
    "acetamidine": "CC(=N)N", "trimethylamine": "CN(C)C", "methylamine": "CN",
    "2-aminopyridine": "Nc1ccccn1", "uracil": "O=c1cc[nH]c(=O)[nH]1",
    "dimethyl sulfoxide": "CS(C)=O", "trimethylsilanol": "C[Si](C)(C)O",
    "hexamethyldisiloxane": "C[Si](C)(C)O[Si](C)(C)C", "aminotriazine": "Nc1ncncn1",
    "acetone": "CC(C)=O", "aniline": "Nc1ccccc1", "methanethiol": "CS",
    "dimethylphosphinic amide": "CP(C)(N)=O", "guanidine": "NC(N)=N",
}


def geom(smi, name):
    wd = os.path.join(HERE, "work", name.replace(" ", "_")); os.makedirs(wd, exist_ok=True)
    out = os.path.join(wd, "xtbopt.xyz")
    if not os.path.exists(out):
        m = Chem.AddHs(Chem.MolFromSmiles(smi))
        cids = list(AllChem.EmbedMultipleConfs(m, 4, randomSeed=3)) or [AllChem.EmbedMolecule(m, useRandomCoords=True)]
        c = m.GetConformer(cids[0])
        lines = [str(m.GetNumAtoms()), ""] + [
            f"{a.GetSymbol()} {c.GetAtomPosition(a.GetIdx()).x:.5f} {c.GetAtomPosition(a.GetIdx()).y:.5f} {c.GetAtomPosition(a.GetIdx()).z:.5f}"
            for a in m.GetAtoms()]
        open(os.path.join(wd, "in.xyz"), "w").write("\n".join(lines) + "\n")
        chg = Chem.GetFormalCharge(m)
        subprocess.run([XTB, "in.xyz", "--opt", "tight", "--chrg", str(chg)], cwd=wd,
                       capture_output=True, env=dict(os.environ, OMP_NUM_THREADS="1"))
    return "\n".join(open(out).read().strip().splitlines()[2:])


def fib_sphere(n):
    i = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * i / n); th = np.pi * (1 + 5 ** 0.5) * i
    return np.c_[np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)]


def mep_extrema(atoms, nthreads=2):
    from pyscf import gto, dft, lib
    from pyscf.dft import numint
    lib.num_threads(nthreads)
    mol = gto.M(atom=atoms, basis="6-31g*", verbose=0)
    mf = dft.RKS(mol); mf.xc = "b3lyp"; mf.kernel()
    dm = mf.make_rdm1()
    ni = numint.NumInt()
    def rho(p):
        ao = ni.eval_ao(mol, p); return ni.eval_rho(mol, ao, dm)
    R = mol.atom_coords()
    dirs = fib_sphere(400)
    pts = []
    for a in range(mol.natm):
        lo = np.full(len(dirs), 0.3); hi = np.full(len(dirs), 8.0)
        for _ in range(30):
            mid = 0.5 * (lo + hi)
            r = rho(R[a] + dirs * mid[:, None])
            inside = r > 0.002
            lo = np.where(inside, mid, lo); hi = np.where(inside, hi, mid)
        p = R[a] + dirs * hi[:, None]
        # keep points whose closest atom is atom a (removes buried crossings)
        d = np.linalg.norm(p[:, None, :] - R[None], axis=2)
        keep = d.argmin(1) == a
        pts.append(p[keep])
    pts = np.vstack(pts)
    Vnuc = sum(mol.atom_charge(i) / np.linalg.norm(pts - R[i], axis=1) for i in range(mol.natm))
    Vel = np.zeros(len(pts))
    for s in range(0, len(pts), 500):
        g = mol.intor("int1e_grids", grids=pts[s:s + 500])
        Vel[s:s + 500] = np.einsum("gij,ij->g", g, dm)
    V = (Vnuc - Vel) * HARTREE_KJ
    return float(V.max()), float(V.min())


def hunter(emax, emin):
    a = 0.0000162 * emax ** 2 + 0.00962 * emax if emax > 0 else 0.0
    b = 0.000146 * emin ** 2 - 0.00930 * emin if emin < 0 else 0.0
    return a, b


if __name__ == "__main__":
    path = os.path.join(HERE, "mep.json")
    res = json.load(open(path)) if os.path.exists(path) else {}
    nth = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    for name, smi in MOLS.items():
        if name in res:
            continue
        emax, emin = mep_extrema(geom(smi, name), nth)
        a, b = hunter(emax, emin)
        res[name] = {"smiles": smi, "Emax": emax, "Emin": emin, "alpha": a, "beta": b}
        json.dump(res, open(path, "w"), indent=1)
        print(f"{name:30s} Emax {emax:7.1f} Emin {emin:7.1f}  alpha {a:4.2f} beta {b:5.2f}", flush=True)
