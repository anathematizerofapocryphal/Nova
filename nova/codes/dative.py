"""Dative (Lewis acid-base) letters: binding free energies and solvent competition.

Letters would be Lewis-acid sites (B, Al) and Lewis-base sites (N, P, O),
patterned like H-bond donor/acceptor patterns.  The per-contact recognition
energy is the adduct free energy MINUS what the solvent takes away:
  apolar solvent: nothing competes
  NH3 solvent:    NH3 occupies acid sites (A.NH3)
  SO2 solvent:    SO2 occupies base sites (base.SO2)
  CO2 solvent:    CO2 weakly occupies base sites
Method: GFN2-xTB geometries + RRHO, B3LYP-D3BJ/def2-TZVP gas energies,
IEF-PCM (def2-SVP) for the solvent dielectric.  One task per species, saved
on finish (data/<name>.json).  Usage: python dative.py [workers]
"""
import json, os, re, subprocess, sys, time
from concurrent.futures import ProcessPoolExecutor, as_completed
from rdkit import Chem
from rdkit.Chem import AllChem

XTB = "/tmp/claude-0/s/494505667444/scratchpad/tools/xtb-dist/bin/xtb"
HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(HERE, "dative_data"); os.makedirs(D, exist_ok=True)

SPECIES = {
    "BMe3": "CB(C)C", "AlMe3": "C[Al](C)C",
    "NMe3": "CN(C)C", "pyridine": "c1ccncc1", "lutidine": "Cc1cccc(C)n1", "PMe3": "CP(C)C",
    "MeCN": "CC#N", "NH3": "N", "Me2O": "COC", "SO2": "O=S=O", "CO2": "O=C=O",
    "BMe3.NMe3": "C[B-](C)(C)[N+](C)(C)C", "BMe3.pyridine": "C[B-](C)(C)[n+]1ccccc1",
    "BMe3.lutidine": "Cc1ccc[c](C)[n+]1[B-](C)(C)C", "BMe3.PMe3": "C[B-](C)(C)[P+](C)(C)C",
    "BMe3.MeCN": "CC#[N+][B-](C)(C)C", "BMe3.NH3": "C[B-](C)(C)[NH3+]", "BMe3.Me2O": "C[B-](C)(C)[O+](C)C",
    "AlMe3.NMe3": "C[Al-](C)(C)[N+](C)(C)C", "AlMe3.pyridine": "C[Al-](C)(C)[n+]1ccccc1",
    "AlMe3.NH3": "C[Al-](C)(C)[NH3+]",
    "NMe3.SO2": "CN(C)C.O=S=O", "pyridine.SO2": "c1ccncc1.O=S=O", "pyridine.CO2": "c1ccncc1.O=C=O",
}
EPS = {"apolar": 2.4, "NH3": 22.4, "SO2": 15.0, "CO2": 1.6}
TEMPS = {"apolar": 298.15, "NH3": 240.0, "SO2": 250.0, "CO2": 260.0}


def task(name):
    out = os.path.join(D, name + ".json")
    if os.path.exists(out):
        return name + " cached"
    try:  # claim the task so a second copy of this script skips it
        os.close(os.open(out + ".lock", os.O_CREAT | os.O_EXCL))
    except FileExistsError:
        return name + " claimed by another worker"
    t0 = time.time()
    wd = os.path.join(HERE, "work_dative", name.replace(".", "_")); os.makedirs(wd, exist_ok=True)
    m = Chem.AddHs(Chem.MolFromSmiles(SPECIES[name], sanitize=True))
    cids = list(AllChem.EmbedMultipleConfs(m, 6, randomSeed=11))
    if not cids:
        AllChem.EmbedMolecule(m, useRandomCoords=True, randomSeed=11); cids = [0]
    env = dict(os.environ, OMP_NUM_THREADS="1")
    best = None
    for c in cids:
        conf = m.GetConformer(c)
        if "." in SPECIES[name]:  # push the two fragments to contact distance via xTB
            pass
        xyz = [str(m.GetNumAtoms()), ""] + [
            f"{a.GetSymbol()} {conf.GetAtomPosition(a.GetIdx()).x:.4f} {conf.GetAtomPosition(a.GetIdx()).y:.4f} {conf.GetAtomPosition(a.GetIdx()).z:.4f}"
            for a in m.GetAtoms()]
        open(os.path.join(wd, f"c{c}.xyz"), "w").write("\n".join(xyz) + "\n")
        r = subprocess.run([XTB, f"c{c}.xyz", "--opt", "tight", "--namespace", f"c{c}"], cwd=wd,
                           capture_output=True, text=True, env=env)
        e = re.findall(r"TOTAL ENERGY\s+(-?\d+\.\d+)", r.stdout)
        if e and os.path.exists(os.path.join(wd, f"c{c}.xtbopt.xyz")) and (best is None or float(e[-1]) < best[0]):
            best = (float(e[-1]), c)
    open(os.path.join(wd, "t.inp"), "w").write("$thermo\n   temp=240.00,250.00,260.00,298.15\n$end\n")
    r = subprocess.run([XTB, f"c{best[1]}.xtbopt.xyz", "--ohess", "tight", "--input", "t.inp", "--namespace", "h"],
                       cwd=wd, capture_output=True, text=True, env=env)
    G = {}
    for line in r.stdout.splitlines():
        p = line.split()
        if len(p) >= 5 and re.fullmatch(r"\d{3}\.\d+", p[0]):
            G[p[0]] = float(p[4])
    atoms = "\n".join(open(os.path.join(wd, "h.xtbopt.xyz")).read().strip().splitlines()[2:])
    from pyscf import gto, dft, lib
    from pyscf.dispersion import dftd3
    lib.num_threads(1)
    def scf(basis, eps=None):
        mol = gto.M(atom=atoms, basis=basis, verbose=0)
        mf = dft.RKS(mol).density_fit(); mf.xc = "b3lyp"
        if eps:
            mf = mf.PCM(); mf.with_solvent.eps = eps
        return float(mf.kernel())
    res = {"name": name, "G_rrho": G, "E_tz": scf("def2-tzvp"),
           "E_d3": float(dftd3.DFTD3Dispersion(gto.M(atom=atoms, basis="sto-3g", verbose=0), xc="b3lyp",
                                               version="d3bj").get_dispersion()["energy"]),
           "imag": "significant imaginary" in r.stdout}
    e_svp = scf("def2-svp")
    res["dG_pcm"] = {k: scf("def2-svp", v) - e_svp for k, v in EPS.items()}
    res["sec"] = time.time() - t0
    json.dump(res, open(out, "w"))
    os.remove(out + ".lock")
    return f"{name} {res['sec']:.0f}s imag={res['imag']}"


if __name__ == "__main__":
    nw = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    names = sorted(SPECIES, key=lambda n: Chem.AddHs(Chem.MolFromSmiles(SPECIES[n])).GetNumAtoms())
    with ProcessPoolExecutor(nw) as ex:
        for f in as_completed([ex.submit(task, n) for n in names]):
            print(f.result(), flush=True)
    print("ALLDONE", flush=True)
