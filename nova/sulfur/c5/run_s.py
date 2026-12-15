"""ws9: Container 5's cohesion protocol (coh task, unchanged) on S-rich backbone 4-mers for liquid S8.
Methyl-capped 4-mers, one S8-matched letter per residue (best S8 set in cellmodels/RESULTS.md, round 2):
CH2-O-tBu (ether), CH2-NMe2 (tertiary amine), CH2-SCN (thiocyanate), isobutyl.
delta then comes from analyze_s.py with C5's proportional fit (calibrants copied from ws5-cryo res/).
Usage: python run_s.py NPROC   (resumes; finished tasks have res/coh_<name>.json)"""
import os, sys, json, traceback
from multiprocessing import Pool
import run, common
R = ["COC(C)(C)C", "CN(C)C", "CSC#N", "CC(C)C"]
SRICH = {
    "S0_S8ring":          "S1SSSSSSS1",   # self-check: the protocol on the solvent itself (estimated delta 25.6 at 400 K)
    "S1_disulfide":       "C" + "".join(f"C({r})SS" for r in R) + "C",
    "S2_tetrasulfide":    "C" + "".join(f"C({r})SSSS" for r in R) + "C",
    "S3_thiophosphonate": "C" + "".join(f"P(=S)({r})S" for r in R) + "C",
    "S4_thioborane":      "C" + "".join(f"B({r})S" for r in R) + "C",
    "S5_thiazyl":         "C" + "".join(f"S({r})=N" for r in R) + "C",
    # fair comparison: the existing backbones with the same S8 letters (C5's tet_* 4-mers carry a/p/b/s letters)
    "P1_phosphoramidate_S8let": "C" + "".join(f"COP(=O)({r})N" for r in R) + "C",
    "P2_phosphazene_S8let":     "C" + "".join(f"N=P(C)({r})" for r in R) + "C",
}
_orig = run.solute_smiles
def smi(name): return SRICH[name[4:]] if name.startswith("srx:") else _orig(name)
run.solute_smiles = smi
TASKS = [f"coh:srx:{k}" for k in SRICH]
def one(t):
    out = os.path.join(common.RES, t.replace(":", "_") + ".json")
    if os.path.exists(out): return t, "skip"
    wd = os.path.join(common.WORK, t.replace(":", "_")); os.makedirs(wd, exist_ok=True)
    try:
        d = run.task_coh(":".join(t.split(":")[1:]), wd); common.save(out, d); return t, "ok"
    except Exception:
        open(os.path.join(wd, "ERROR.txt"), "w").write(traceback.format_exc()); return t, "fail"
if __name__ == "__main__":
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 2) as p:
        for t, s in p.imap_unordered(one, TASKS): print(t, s, flush=True)
