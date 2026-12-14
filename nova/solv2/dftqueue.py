"""Chunked, parallel DFT queue for the solvolysis screen.

Tasks are small and independent; each writes its own result file on finish,
so a stop loses at most the tasks in flight.
  gas task  (species):          data/gas/<id>.json   E[B3LYP/def2-TZVP], E_D3BJ, E[B3LYP/def2-SVP]
  pcm task  (species, solvent): data/pcm/<id>_<solvent>.json   dG_PCM at B3LYP/def2-SVP
Order: all gas tasks (small molecules first), then PCM tasks solvent by
solvent (NH3, H2O, then the rest) so each solvent's table completes early.
Usage: python queue.py [workers]      (1 thread per worker)
"""
import json, os, sys, time
from concurrent.futures import ProcessPoolExecutor, as_completed
from rdkit import Chem
from reactions import SOLVENTS, reactions, species
from run import load, sid, DATA

GAS = os.path.join(DATA, "gas"); PCM = os.path.join(DATA, "pcm")
os.makedirs(GAS, exist_ok=True); os.makedirs(PCM, exist_ok=True)
ORDER = ["H2SO4", "HF", "SO2", "CO2", "H2S", "HCN", "HCONH2", "N2H4"]


def natoms(smi):
    return Chem.AddHs(Chem.MolFromSmiles(smi)).GetNumAtoms()


def gas_path(smi): return os.path.join(GAS, sid(smi) + ".json")
def pcm_path(smi, s): return os.path.join(PCM, f"{sid(smi)}_{s}.json")


def _scf(atoms, basis, eps=None):
    from pyscf import gto, dft
    mol = gto.M(atom=atoms, basis=basis, verbose=0)
    mf = dft.RKS(mol).density_fit(); mf.xc = "b3lyp"; mf.conv_tol = 1e-9
    if eps is not None:
        mf = mf.PCM(); mf.with_solvent.method = "IEF-PCM"; mf.with_solvent.eps = eps
    e = mf.kernel()
    if not mf.converged:
        mf = mf.newton(); e = mf.kernel()
    return float(e), bool(mf.converged)


def atoms_of(smi):
    return "\n".join(load(smi)["xyz"].strip().splitlines()[2:])


def task_gas(smi):
    from pyscf import lib, gto
    from pyscf.dispersion import dftd3
    lib.num_threads(1)
    t0 = time.time()
    d = load(smi)  # reuse anything the earlier serial run already computed
    a = atoms_of(smi)
    out = {"smiles": smi}
    out["E_gas"] = d["E_gas"] if "E_gas" in d else _scf(a, "def2-tzvp")[0]
    out["E_gas_svp"] = d["E_gas_svp"] if "E_gas_svp" in d else _scf(a, "def2-svp")[0]
    mol = gto.M(atom=a, basis="sto-3g", verbose=0)
    out["E_d3"] = float(dftd3.DFTD3Dispersion(mol, xc="b3lyp", version="d3bj").get_dispersion()["energy"])
    out["sec"] = time.time() - t0
    json.dump(out, open(gas_path(smi), "w"))
    return f"gas {smi} {out['sec']:.0f}s"


def task_pcm(smi, s):
    from pyscf import lib
    lib.num_threads(1)
    t0 = time.time()
    e_svp = json.load(open(gas_path(smi)))["E_gas_svp"]
    e, ok = _scf(atoms_of(smi), "def2-svp", SOLVENTS[s][2])
    json.dump({"smiles": smi, "solvent": s, "dG": e - e_svp, "conv": ok, "sec": time.time() - t0},
              open(pcm_path(smi, s), "w"))
    return f"pcm {s} {smi} {time.time()-t0:.0f}s"


def pcm_tasks():
    need = {}
    for _, s, r, p in reactions():
        for x in r + p:
            need.setdefault(s, set()).add(x)
    out = []
    for s in ORDER:
        for smi in sorted(need[s], key=natoms):
            out.append((smi, s))
    return out


if __name__ == "__main__":
    nw = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    sp = sorted(species(), key=natoms)
    todo = [smi for smi in sp if not os.path.exists(gas_path(smi))]
    print(f"gas tasks left: {len(todo)}", flush=True)
    with ProcessPoolExecutor(nw) as ex:
        for f in as_completed([ex.submit(task_gas, s) for s in todo]):
            try: print(f.result(), flush=True)
            except Exception as e: print('FAIL', e, flush=True)
    todo = [(m, s) for m, s in pcm_tasks() if not os.path.exists(pcm_path(m, s))]
    print(f"pcm tasks left: {len(todo)}", flush=True)
    with ProcessPoolExecutor(nw) as ex:
        futs = [ex.submit(task_pcm, m, s) for m, s in todo]
        for f in as_completed(futs):
            try: print(f.result(), flush=True)
            except Exception as e: print('FAIL', e, flush=True)
    print("ALLDONE", flush=True)
