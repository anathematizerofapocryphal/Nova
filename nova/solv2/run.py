"""Pipeline: RDKit conformers -> GFN2-xTB opt + Hessian (RRHO at several T)
-> B3LYP/def2-TZVP (RI) gas single point + IEF-PCM per needed solvent.
Results cached as JSON in data/<id>.json.  Usage: python run.py xtb | dft
"""
import json, os, subprocess, sys, hashlib, re
from concurrent.futures import ProcessPoolExecutor
from rdkit import Chem
from rdkit.Chem import AllChem
from reactions import SOLVENTS, reactions, species

XTB = "/tmp/claude-0/s/494505667444/scratchpad/tools/xtb-dist/bin/xtb"
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data"); os.makedirs(DATA, exist_ok=True)
EMBED_ALT = {"CN=S=NC": "C[N-][S+]=NC", "CN=S=O": "C[N-][S+]=O"}
TEMPS = [200.0, 240.0, 273.15, 280.0, 298.15]


def sid(smi):
    return hashlib.md5(smi.encode()).hexdigest()[:10]


def load(smi):
    p = os.path.join(DATA, sid(smi) + ".json")
    return json.load(open(p)) if os.path.exists(p) else {"smiles": smi}


def save(d):
    json.dump(d, open(os.path.join(DATA, sid(d["smiles"]) + ".json"), "w"), indent=1)


def xyz_block(mol, cid):
    conf = mol.GetConformer(cid)
    lines = [str(mol.GetNumAtoms()), ""]
    for a in mol.GetAtoms():
        p = conf.GetAtomPosition(a.GetIdx())
        lines.append(f"{a.GetSymbol()} {p.x:.5f} {p.y:.5f} {p.z:.5f}")
    return "\n".join(lines) + "\n"


def run_xtb(smi):
    d = load(smi)
    if "G_rrho" in d:
        return smi, "cached"
    wd = os.path.join(HERE, "work", sid(smi)); os.makedirs(wd, exist_ok=True)
    mol = Chem.AddHs(Chem.MolFromSmiles(EMBED_ALT.get(smi, smi)))  # alt bond orders only to embed
    n = mol.GetNumAtoms()
    cids = list(AllChem.EmbedMultipleConfs(mol, numConfs=1 if n <= 4 else 8, randomSeed=7))
    if not cids:
        cids = list(AllChem.EmbedMultipleConfs(mol, numConfs=4, randomSeed=7, useRandomCoords=True))
    if not cids:
        return smi, "FAILED embed"
    env = dict(os.environ, OMP_NUM_THREADS="1")
    best = None
    for c in cids:
        f = os.path.join(wd, f"c{c}.xyz"); open(f, "w").write(xyz_block(mol, c))
        r = subprocess.run([XTB, f"c{c}.xyz", "--opt", "tight", "--namespace", f"c{c}"],
                           cwd=wd, capture_output=True, text=True, env=env)
        m = re.findall(r"TOTAL ENERGY\s+(-?\d+\.\d+)", r.stdout)
        if m and os.path.exists(os.path.join(wd, f"c{c}.xtbopt.xyz")):
            e = float(m[-1])
            if best is None or e < best[0]:
                best = (e, c)
    if best is None:
        return smi, "FAILED opt"
    tin = os.path.join(wd, "thermo.inp")
    open(tin, "w").write("$thermo\n   temp=" + ",".join(f"{t:.2f}" for t in TEMPS) + "\n$end\n")
    r = subprocess.run([XTB, f"c{best[1]}.xtbopt.xyz", "--ohess", "tight", "--input", "thermo.inp",
                        "--namespace", "h"], cwd=wd, capture_output=True, text=True, env=env)
    G = {}
    for line in r.stdout.splitlines():
        p = line.split()
        if len(p) >= 5 and re.fullmatch(r"\d{3}\.\d+", p[0]):
            G[p[0]] = float(p[4])
    imag = re.findall(r"significant imaginary frequency", r.stdout)
    geo = open(os.path.join(wd, "h.xtbopt.xyz")).read()
    d.update({"xyz": geo, "G_rrho": G, "E_xtb": best[0], "imag": bool(imag)})
    save(d)
    return smi, f"ok imag={bool(imag)}"


def safe_xtb(smi):
    try:
        return run_xtb(smi)
    except Exception as e:
        return smi, f"FAILED {e}"


def needed_pcm():
    need = {}
    for _, s, r, p in reactions():
        for x in r + p:
            need.setdefault(x, set()).add(s)
    return need


def run_dft(smi, solvents):
    """Gas: B3LYP/def2-TZVP (RI).  Solvation: IEF-PCM at B3LYP/def2-SVP
    (E_pcm - E_gas in the same basis).  D3(BJ) added separately."""
    from pyscf import gto, dft, lib
    lib.num_threads(4)
    d = load(smi)
    lines = d["xyz"].strip().splitlines()[2:]
    def scf(basis, eps=None):
        mol = gto.M(atom="\n".join(lines), basis=basis, verbose=0)
        mf = dft.RKS(mol).density_fit(); mf.xc = "b3lyp"; mf.conv_tol = 1e-9
        if eps is not None:
            mf = mf.PCM(); mf.with_solvent.method = "IEF-PCM"; mf.with_solvent.eps = eps
        e = mf.kernel()
        if not mf.converged:
            mf = mf.newton(); e = mf.kernel()
        return e, mf.converged
    if "E_gas" not in d:
        d["E_gas"], ok = scf("def2-tzvp"); d["gas_conv"] = ok; save(d)
    if "E_d3" not in d:
        from pyscf import gto as g2
        from pyscf.dispersion import dftd3
        mol = g2.M(atom="\n".join(lines), basis="sto-3g", verbose=0)
        d["E_d3"] = float(dftd3.DFTD3Dispersion(mol, xc="b3lyp", version="d3bj").get_dispersion()["energy"]); save(d)
    if "E_gas_svp" not in d:
        d["E_gas_svp"], _ = scf("def2-svp"); save(d)
    d.setdefault("dG_pcm_svp", {})
    for s in sorted(solvents):
        if s in d["dG_pcm_svp"]:
            continue
        e, ok = scf("def2-svp", SOLVENTS[s][2])
        d["dG_pcm_svp"][s] = e - d["E_gas_svp"]; save(d)
    return smi


if __name__ == "__main__":
    mode = sys.argv[1]
    sp = species()
    if mode == "xtb":
        with ProcessPoolExecutor(4) as ex:
            for smi, st in ex.map(safe_xtb, sp):
                print(f"{smi:40s} {st}", flush=True)
    elif mode == "dft":
        need = needed_pcm()
        solvent_mols = {v[0] for v in SOLVENTS.values()}
        order = sorted(sp, key=lambda s: Chem.AddHs(Chem.MolFromSmiles(s)).GetNumAtoms())
        for smi in order:
            sv = need.get(smi, set())
            run_dft(smi, sv)
            print("done", smi, sorted(sv), flush=True)
