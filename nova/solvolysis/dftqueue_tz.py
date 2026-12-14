"""TZVP-PCM basis-set check (copy of dftqueue2 writing data/pcm_tz). Faster PCM stage, same results.

Differences from dftqueue.py (accuracy unchanged, conv_tol 1e-9 as before):
  * one task per MOLECULE covering all solvents it still needs; each
    solvent's SCF starts from the previous converged density (dm0), so it
    needs far fewer iterations; solvents ordered by dielectric so
    neighbouring densities are similar
  * tasks scheduled largest-first (longest-processing-time) to avoid a
    lone straggler at the end
  * every (molecule, solvent) result is still written to its own file the
    moment it converges, so a stop loses at most one SCF per worker
Usage: python dftqueue2.py [workers] [--check]
"""
import json, os, sys, time
from concurrent.futures import ProcessPoolExecutor, as_completed
from rdkit import Chem
from reactions import SOLVENTS
from dftqueue import pcm_tasks, gas_path, atoms_of, natoms, DATA
PCMTZ = os.path.join(DATA, "pcm_tz"); os.makedirs(PCMTZ, exist_ok=True)
from run import sid
def pcm_path(smi, s): return os.path.join(PCMTZ, f"{sid(smi)}_{s}.json")



def build(atoms, basis="def2-tzvp"):
    from pyscf import gto
    return gto.M(atom=atoms, basis=basis, verbose=0)


def scf(mol, eps=None, dm0=None):
    from pyscf import dft
    mf = dft.RKS(mol).density_fit(); mf.xc = "b3lyp"; mf.conv_tol = 1e-9
    if eps is not None:
        mf = mf.PCM(); mf.with_solvent.method = "IEF-PCM"; mf.with_solvent.eps = eps
    e = mf.kernel(dm0=dm0)
    if not mf.converged:
        mf = mf.newton(); e = mf.kernel(dm0=mf.make_rdm1())
    return float(e), bool(mf.converged), mf.make_rdm1(), mf.cycles if hasattr(mf, "cycles") else None


def task_mol(smi, solvents, check=False):
    from pyscf import lib
    lib.num_threads(1)
    mol = build(atoms_of(smi))
    e_svp = json.load(open(gas_path(smi)))["E_gas"]
    dm = None
    done = []
    for s in sorted(solvents, key=lambda s: SOLVENTS[s][2]):
        t0 = time.time()
        e, ok, dm, cyc = scf(mol, SOLVENTS[s][2], dm)
        rec = {"smiles": smi, "solvent": s, "dG": e - e_svp, "conv": ok, "sec": time.time() - t0, "cycles": cyc}
        if check:
            return rec
        json.dump(rec, open(pcm_path(smi, s), "w"))
        done.append(f"{s}:{rec['sec']:.0f}s")
    return f"{smi} " + " ".join(done)


if __name__ == "__main__":
    nw = int(sys.argv[1]) if len(sys.argv) > 1 and not sys.argv[1].startswith("-") else 3
    if "--check" in sys.argv:
        # recompute one stored value with the new route and compare
        smi, s = "CC(=O)NC", "NH3"
        old = json.load(open(pcm_path(smi, s)))["dG"]
        new = task_mol(smi, [s], check=True)
        print(f"check {smi} {s}: stored {old:.8f} new {new['dG']:.8f} diff {abs(old-new['dG']):.1e} Eh")
        sys.exit()
    todo = {}
    for m, s in pcm_tasks():
        if not os.path.exists(pcm_path(m, s)):
            todo.setdefault(m, []).append(s)
    order = sorted(todo, key=lambda m: -natoms(m) * len(todo[m]))
    print(f"molecules left: {len(order)}, (mol,solvent) pairs left: {sum(map(len, todo.values()))}", flush=True)
    with ProcessPoolExecutor(nw) as ex:
        for f in as_completed([ex.submit(task_mol, m, todo[m]) for m in order]):
            print(f.result(), flush=True)
    print("ALLDONE", flush=True)
