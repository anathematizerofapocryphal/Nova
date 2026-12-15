"""WS1 fold control: CREST (GFN-FF + ALPB) conformer ensembles -> Boltzmann contact frequencies -> signal.
usage: python run.py [ncpu] [mode]   mode = squick | quick | mquick | full ; tasks skip if res/<tag>.json exists."""
import os, sys, json, random, subprocess, shutil, itertools, multiprocessing as mp
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.append(os.path.join(HERE, "..", "foldscreen"))
import foldscreen as fs
CREST = os.environ.get("CREST", "/tmp/claude-0/s/896897913777/scratchpad/crest/crest/crest")
WORK = os.environ.get("F2WORK", "/tmp/claude-0/s/896897913777/scratchpad/f2work")
FAMS = ["mixPA_BN_one", "phosphoramidate", "aminoborane", "thiazyl_phos", "peptide"]
LENS = [12, 20]; SOLV = ["ch2cl2", "acetone", "acetonitrile", "hexane"]
NSEQ = int(os.environ.get("F2NSEQ", "4")); NREP = 2
HART = 2625.4996

def seqs(fam, L, n=8, alpha="apbs"):
    r = random.Random(f"{fam}|{L}|{alpha}")
    return ["".join(r.choice(alpha) for _ in range(L)) for _ in range(n)]

def tasks():
    T = []
    for L in LENS:              # all L=12 conditions first (compute budget), family order kept within
        for fam in FAMS:
            for solv in SOLV:
                for i, q in enumerate(seqs(fam, L)[:NSEQ]):
                    for rep in range(NREP):
                        T.append((fam, L, solv, q, rep))
    return T

def tag(fam, L, solv, q, rep): return f"{fam}_L{L}_{solv}_{q}_r{rep}"

def read_ens(fn):
    L = open(fn).read().split("\n"); out = []; i = 0
    while i < len(L) and L[i].strip():
        n = int(L[i]); e = float(L[i + 1].split()[0])
        X = np.array([[float(v) for v in l.split()[1:4]] for l in L[i + 2:i + 2 + n]])
        out.append((e, X)); i += n + 2
    return out

def run(t):
    fam, L, solv, q, rep = t; tg = tag(*t)
    out = os.path.join(HERE, "res", tg + ".json")
    if os.path.exists(out): return tg, "skip"
    wd = os.path.join(WORK, tg); shutil.rmtree(wd, ignore_errors=True); os.makedirs(wd)
    m, bb, smi = fs.build(fam, q)
    mode = sys.argv[2] if len(sys.argv) > 2 else "quick"
    env = dict(os.environ, OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_STACKSIZE="1G",
               OPENBLAS_CORETYPE="Haswell")   # static CREST 3.0.2 OpenBLAS crashes (free(): invalid pointer) on AVX-512 hosts
    fn = os.path.join(wd, "crest_conformers.xyz")
    for k in range(4):   # new embedding per try; last try ignores CREST's reference-topology check
        ps = AllChem.ETKDGv3(); ps.randomSeed = 7919 * (rep + 1) + 13 + 1000 * k; ps.useRandomCoords = True
        if AllChem.EmbedMolecule(m, ps) != 0: continue
        try: AllChem.UFFOptimizeMolecule(m, maxIters=2000)
        except Exception: pass
        open(os.path.join(wd, "in.xyz"), "w").write(fs.xyz_block(m, m.GetConformer().GetPositions()))
        cmd = [CREST, "in.xyz", "--gfnff", "--alpb", solv, "-T", "1"] + ([] if mode == "full" else ["--" + mode]) + ["--len", os.environ.get("F2LEN", "x0.3")] \
              + (["--noreftopo"] if k == 3 else [])
        with open(os.path.join(wd, "crest.log"), "w") as lg:
            rc = subprocess.call(cmd, cwd=wd, stdout=lg, stderr=subprocess.STDOUT, env=env)
        if os.path.exists(fn): break
    if not os.path.exists(fn): return tg, f"crest-fail rc={rc}"
    ens = read_ens(fn); e0 = min(e for e, _ in ens)
    nres = max(r for r, _ in bb) + 1
    low = [[(e - e0) * HART, sorted(fs.contacts(X, bb, nres))] for e, X in ens]
    json.dump({"fam": fam, "L": L, "solv": solv, "seq": q, "rep": rep, "smiles": smi, "mode": mode,
               "nconf": len(ens), "tries": k + 1, "low": low}, open(out, "w"))
    shutil.rmtree(wd, ignore_errors=True)
    return tg, f"ok n={len(ens)}"

if __name__ == "__main__":
    os.makedirs(os.path.join(HERE, "res"), exist_ok=True)
    n = int(sys.argv[1]) if len(sys.argv) > 1 else os.cpu_count()
    T = tasks()
    if os.environ.get("F2ONLY"): T = [t for t in T if tag(*t).startswith(os.environ["F2ONLY"])]
    with mp.Pool(n) as p:
        for tg, st in p.imap_unordered(run, T, chunksize=1): print(tg, st, flush=True)
