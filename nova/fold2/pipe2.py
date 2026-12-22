"""WS1 fold control, checkpointed sampler (replaces one-shot CREST runs, 15 Dec).
Per task (family, L, solvent, sequence, replicate), every stage saves before the next starts (< ~15 min each):
  init : RDKit embed + UFF, GFN-FF/ALPB optimisation with xtb (topology checked; new embedding on failure)
  md_k : GFN-FF/ALPB metadynamics piece k with xtb (300 K, 1.0 fs, no SHAKE (GFN-FF gives xtb no bonds to constrain), H mass 4), continuing from piece k-1
         (geometry + velocities via mdrestart). Bias (kpush, alpha) cycles through 6 CREST-like settings.
  opt_k: up to 120 evenly spaced snapshots of piece k optimised one by one with xtb --opt (GFN-FF/ALPB), reduced with CREGEN
         (ewin 10 kcal/mol); piece trajectory then deleted.
  final: CREGEN over all opt_k (ewin 10 kcal/mol) -> contacts per conformer -> res2/<tag>.json
Checkpoints (small: cur.xyz, mdrestart, opt_k.xyz.gz, state) live in ck/<tag>/ inside the repo and are pushed.
usage: python pipe2.py [ncpu]     (resumes from the last finished stage of every task)"""
import os, sys, json, gzip, shutil, subprocess, multiprocessing as mp, time
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.append(os.path.join(HERE, "..", "foldscreen"))
import foldscreen as fs
from run import FAMS, LENS, SOLV, seqs, tag
XTB = fs.XTB
CREST = os.environ.get("CREST", "/tmp/claude-0/s/896897913777/scratchpad/crest/crest/real/crest")
WORK = os.environ.get("F2WORK", "/tmp/claude-0/s/896897913777/scratchpad/f2work2")
CK = os.path.join(HERE, "ck"); RES = os.path.join(HERE, "res2")
HART = 2625.4996; NREP = 2; NSEQ = int(os.environ.get("F2NSEQ", "4"))
NATCAP = 200   # 22 Dec: kpush stops growing with Nat above 200 atoms (mPE control, 302 atoms: bias detached atoms)
BIAS = [(1.5, 1.3), (0.75, 1.3), (0.375, 1.3), (1.5, 0.78), (0.75, 0.78), (0.375, 0.78)]  # kpush = f*1e-3*Nat Eh, alpha bohr^-2 (halved 15 Dec 03:10: MD overheated)
PIECE_PS = {12: 50.0, 20: 25.0, 30: 15.0}       # keeps one piece under ~12 min on one core
GAS_FALLBACK = False                               # ctrl.py sets True
NOPT = 120                                         # snapshots optimised per piece (ctrl.py lowers it)
TOTAL_PS = float(os.environ.get("F2TOTAL", "450"))  # = CREST squick --len x0.3 (6 x 75 ps); L=20 may be raised by gate
ENV = dict(os.environ, OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_STACKSIZE="1G", OPENBLAS_CORETYPE="Haswell")

def tasks():   # F2FAMS = comma list restricts families (optional)
    ff = os.path.join(HERE, "fams.txt")   # families this container runs (15 Dec: aminoborane, thiazyl_phos -> container 8)
    fams = os.environ["F2FAMS"].split(",") if os.environ.get("F2FAMS") else \
        open(ff).read().split() if os.path.exists(ff) else FAMS
    return [(fam, L, solv, q, rep) for L in LENS for fam in fams for solv in SOLV
            for q in seqs(fam, L)[:NSEQ] for rep in range(NREP)]

def sh(cmd, wd, log):
    with open(os.path.join(wd, log), "w") as f:
        return subprocess.call(cmd, cwd=wd, stdout=f, stderr=subprocess.STDOUT, env=ENV)

BONDS = {}
def intact(x):   # every reference bond < 1.9 A, or < 2.2 A if it involves Si or heavier
    B, n = BONDS["b"], BONDS["n"]
    X = np.array([[float(v) for v in l.split()[1:4]] for l in x[2:2 + n]])
    return bool(np.all(np.linalg.norm(X[B[:, 0]] - X[B[:, 1]], axis=1) < 1.9 + 0.3 * BONDS["heavy"]))

def frames(fn):
    L = open(fn).read().split("\n"); out = []; i = 0
    while i < len(L) and L[i].strip():
        n = int(L[i]); out.append(L[i:i + n + 2]); i += n + 2
    return out

def total_ps(L):
    if L == 12: return TOTAL_PS
    g = os.path.join(HERE, "len_L20.txt")      # REVIEW_14Dec fix 1 gate (decided by gate.py from L=12 verdicts)
    if not os.path.exists(g):
        subprocess.call([sys.executable, os.path.join(HERE, "gate2.py")])
    return TOTAL_PS * (1 / 0.3 if open(g).read().strip() == "x1" else 1.0)

def run(t):
    fam, L, solv, q, rep = t; tg = tag(*t)
    out = os.path.join(RES, tg + ".json")
    if os.path.exists(out): return tg, "skip"
    ck = os.path.join(CK, tg); wd = os.path.join(WORK, tg)
    os.makedirs(ck, exist_ok=True); os.makedirs(wd, exist_ok=True)
    st_fn = os.path.join(ck, "state.json")
    st = json.load(open(st_fn)) if os.path.exists(st_fn) else {"md": 0, "opt": 0}
    save = lambda: json.dump(st, open(st_fn + ".tmp", "w")) or os.replace(st_fn + ".tmp", st_fn)
    m, bb, smi = fs.build(fam, q); nat = m.GetNumAtoms()
    BONDS["b"] = np.array([(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in m.GetBonds()]); BONDS["n"] = nat
    BONDS["heavy"] = np.array([max(b.GetBeginAtom().GetAtomicNum(), b.GetEndAtom().GetAtomicNum()) >= 14 for b in m.GetBonds()])
    # ---- init
    if not os.path.exists(os.path.join(ck, "cur.xyz")):
        k0 = st.get("init_skip", 0)
        for k in range(k0, k0 + 6):
            ps = AllChem.ETKDGv3(); ps.randomSeed = 7919 * (rep + 1) + 13 + 1000 * k; ps.useRandomCoords = True
            if AllChem.EmbedMolecule(m, ps) != 0: continue
            try: AllChem.UFFOptimizeMolecule(m, maxIters=2000)
            except Exception: pass
            open(os.path.join(wd, "in.xyz"), "w").write(fs.xyz_block(m, m.GetConformer().GetPositions()))
            for f in ("xtbopt.xyz", "gfnff_topo", "gfnff_charges", "gfnff_adjacency"):
                if os.path.exists(os.path.join(wd, f)): os.remove(os.path.join(wd, f))
            sh([XTB, "in.xyz", "--gfnff", "--alpb", solv, "--opt"], wd, "init.log")
            fo = os.path.join(wd, "xtbopt.xyz")
            if os.path.exists(fo):
                Y = np.array([[float(v) for v in l.split()[1:4]] for l in open(fo).read().split("\n")[2:2 + nat]])
                if fs.topo_ok(m, Y):
                    shutil.copy(fo, os.path.join(ck, "cur.xyz")); st["init_tries"] = k + 1; save(); break
        else:
            return tg, "init-fail"
    # ---- MD pieces and their optimisation batches
    tot = total_ps(L); pps = PIECE_PS.get(L, 25.0); st.setdefault("pps", [75.0] * st["md"]); save()
    while True:
        k = st["opt"] + 1
        trj = os.path.join(wd, f"piece_{k}.trj")
        if st["md"] >= k and not os.path.exists(trj):   # trajectory lost (work dir wiped): redo that piece
            st["md"] = k - 1; st["pps"] = st["pps"][:k - 1]; save()
        if st["md"] < k:
            if sum(st["pps"]) >= tot: break
            ok = False
            for tr in range(3):                          # incomplete piece (xtb thermostat abort): retry
                f, a = BIAS[(k - 1) % len(BIAS)]
                md = os.path.join(wd, "md"); shutil.rmtree(md, ignore_errors=True); os.makedirs(md)  # clean dir: leftover
                shutil.copy(os.path.join(ck, "cur.xyz"), os.path.join(md, "cur.xyz"))       # xtb files break --metadyn
                rs = os.path.join(ck, "mdrestart"); rst = os.path.exists(rs) and tr == 0
                if rst: shutil.copy(rs, os.path.join(md, "mdrestart"))
                open(os.path.join(md, "md.inp"), "w").write(
                    f"$md\n time={pps}\n temp=300.0\n step=1.0\n shake=0\n hmass=4\n dump=250.0\n"
                    f" restart={'true' if rst else 'false'}\n"
                    f"$metadyn\n save=10\n kpush={f * 1e-3 * min(nat, NATCAP):.4f}\n alp={a}\n$end\n")
                sh([XTB, "cur.xyz", "--gfnff", "--alpb", solv, "--input", "md.inp", "--metadyn"], md, "md.log")
                shutil.copy(os.path.join(md, "md.log"), os.path.join(wd, f"md_{k}.log"))
                src = os.path.join(md, "xtb.trj")
                fr = frames(src) if os.path.exists(src) else []
                ib = next((i for i, x in enumerate(fr) if not intact(x)), None)   # 22 Dec: all-atom integrity
                if ib is not None:     # a bond broke: keep only frames well before it, never the restart file
                    fr = fr[:max(0, ib - 4)]
                    if os.path.exists(os.path.join(md, "mdrestart")): os.remove(os.path.join(md, "mdrestart"))
                if len(fr) >= 0.95 * pps / 0.25 and os.path.exists(os.path.join(md, "mdrestart")): ok = True; break
                if len(fr) >= 24:     # "MD is unstable" abort after >= 6 ps: keep the trajectory minus its last 1 ps
                    fr = fr[:-4]; ok = "partial"; break
            if not ok:
                if k == 1 and st.get("init_skip", 0) < 12:   # start geometry blows up in MD: new embedding
                    os.remove(os.path.join(ck, "cur.xyz")); st["init_skip"] = st.get("init_tries", 1)
                    save(); return run(t)
                if k > 1 and sum(st["pps"]) >= 0.6 * tot:   # late blow-up: finalise with the pieces already done
                    st["short"] = k - 1; save(); break
                return tg, f"md-fail {k}"
            open(trj, "w").write("\n".join("\n".join(x) for x in fr) + "\n")
            open(os.path.join(ck, "cur.xyz.tmp"), "w").write("\n".join(fr[-1]) + "\n")
            os.replace(os.path.join(ck, "cur.xyz.tmp"), os.path.join(ck, "cur.xyz"))
            if ok is True: shutil.copy(os.path.join(md, "mdrestart"), rs)
            elif os.path.exists(rs): os.remove(rs)            # partial piece: next piece starts with fresh velocities
            shutil.rmtree(md, ignore_errors=True)
            st["md"] = k; st["pps"].append(pps if ok is True else len(fr) * 0.25); save()
        bd = os.path.join(wd, f"opt_{k}"); shutil.rmtree(bd, ignore_errors=True); os.makedirs(bd)
        shutil.copy(trj, os.path.join(bd, "snap.xyz"))
        ens = os.path.join(bd, "opt.xyz")
        with open(ens, "w") as o:        # xtb GFN-FF/ALPB optimisation of every snapshot (fixed GFN-FF topology)
            fr = frames(os.path.join(bd, "snap.xyz"))
            for x in fr[::-(-len(fr) // NOPT)]:   # at most 120 evenly spaced snapshots (~10 min at ~5 s each)
                open(os.path.join(bd, "s.xyz"), "w").write("\n".join(x) + "\n")
                if os.path.exists(os.path.join(bd, "xtbopt.xyz")): os.remove(os.path.join(bd, "xtbopt.xyz"))
                sh([XTB, "s.xyz", "--gfnff", "--alpb", solv, "--opt"], bd, "opt.log")
                fo = os.path.join(bd, "xtbopt.xyz")
                if not os.path.exists(fo) and GAS_FALLBACK:   # ALPB opt stuck (mPE control): gas-phase pre-opt, then ALPB
                    gd = os.path.join(bd, "g"); shutil.rmtree(gd, ignore_errors=True); os.makedirs(gd)
                    shutil.copy(os.path.join(bd, "s.xyz"), gd); sh([XTB, "s.xyz", "--gfnff", "--opt"], gd, "opt.log")
                    if os.path.exists(os.path.join(gd, "xtbopt.xyz")):
                        os.replace(os.path.join(gd, "xtbopt.xyz"), os.path.join(gd, "p.xyz"))
                        sh([XTB, "p.xyz", "--gfnff", "--alpb", solv, "--opt"], gd, "opt.log")
                        if os.path.exists(os.path.join(gd, "xtbopt.xyz")): shutil.copy(os.path.join(gd, "xtbopt.xyz"), fo)
                if not os.path.exists(fo): continue
                y = open(fo).read().split("\n"); e = float(y[1].split()[1])
                o.write(f"{y[0]}\n {e:.10f}\n" + "\n".join(y[2:2 + nat]) + "\n")
        if os.path.getsize(ens) == 0:   # chain broke in this piece's MD: drop the piece; finalise if >= 60% already sampled
            if k > 1 and sum(st["pps"][:k - 1]) >= 0.6 * tot:
                st["md"] = k - 1; st["pps"] = st["pps"][:k - 1]; st["short"] = k - 1; save(); os.remove(trj); break
            return tg, f"opt-fail {k}"
        red = cregen(ens, bd)
        with gzip.open(os.path.join(ck, f"opt_{k}.xyz.gz"), "wt") as g: g.write(open(red).read())
        st["opt"] = k; save(); shutil.rmtree(bd, ignore_errors=True); os.remove(trj)
    # ---- final ensemble
    fd = os.path.join(wd, "final"); shutil.rmtree(fd, ignore_errors=True); os.makedirs(fd)
    with open(os.path.join(fd, "all.xyz"), "w") as o:
        for k in range(1, st["opt"] + 1): o.write(gzip.open(os.path.join(ck, f"opt_{k}.xyz.gz"), "rt").read())
    red = cregen(os.path.join(fd, "all.xyz"), fd)
    ens = [(float(x[1].split()[0]), np.array([[float(v) for v in l.split()[1:4]] for l in x[2:]])) for x in frames(red)]
    e0 = min(e for e, _ in ens); nres = max(r for r, _ in bb) + 1
    low = [[(e - e0) * HART, sorted(fs.contacts(X, bb, nres))] for e, X in ens]
    # REVIEW_overextension_15Dec item 5: GFN-FF Hessian RRHO free energy at 240 K for the 20 lowest conformers
    grr = []
    for i, (e, X) in enumerate(ens[:20]):
        hd = os.path.join(fd, f"h{i}"); os.makedirs(hd, exist_ok=True)
        open(os.path.join(hd, "c.xyz"), "w").write(f"{nat}\n\n" + "".join(
            f"{a.GetSymbol()} {x:.6f} {y:.6f} {z:.6f}\n" for a, (x, y, z) in zip(m.GetAtoms(), X)))
        open(os.path.join(hd, "t.inp"), "w").write("$thermo\n temp=240.0\n$end\n")
        sh([XTB, "c.xyz", "--gfnff", "--alpb", solv, "--hess", "--input", "t.inp"], hd, "hess.log")
        g = [l for l in open(os.path.join(hd, "hess.log")) if "G(RRHO) contrib." in l]
        grr.append(float(g[-1].split()[-3]) if g else None)
    for i, gi in enumerate(grr): low[i].append(None if gi is None else gi * HART)
    json.dump({"fam": fam, "L": L, "solv": solv, "seq": q, "rep": rep, "smiles": smi, "method": "pipe2",
               "total_ps": sum(st["pps"]), "npieces": len(st["pps"]), "nconf": len(ens), "state": st, "low": low}, open(out, "w"))
    shutil.rmtree(wd, ignore_errors=True)
    return tg, f"ok n={len(ens)}"

def cregen(fn, wd):
    """CREGEN (RMSD + rotational constants + energy) duplicate removal, 10 kcal/mol window; returns sorted file"""
    shutil.copy(fn, os.path.join(wd, "cg.xyz")); first = frames(fn)[0]
    open(os.path.join(wd, "ref.xyz"), "w").write("\n".join(first) + "\n")
    sh([CREST, "ref.xyz", "--cregen", "cg.xyz", "--ewin", "10.0", "--notopo"], wd, "cregen.log")
    for c in ("cg.xyz.sorted", "crest_ensemble.xyz"):
        if os.path.exists(os.path.join(wd, c)): return os.path.join(wd, c)
    return os.path.join(wd, "cg.xyz")

if __name__ == "__main__":
    os.makedirs(RES, exist_ok=True); os.makedirs(CK, exist_ok=True); os.makedirs(WORK, exist_ok=True)
    n = int(sys.argv[1]) if len(sys.argv) > 1 else os.cpu_count()
    T = tasks()
    if os.environ.get("F2ONLY"): T = [t for t in T if tag(*t).startswith(os.environ["F2ONLY"])]
    with mp.Pool(n) as p:
        for tg, s in p.imap_unordered(run, T, chunksize=1): print(time.strftime("%H:%M"), tg, s, flush=True)
