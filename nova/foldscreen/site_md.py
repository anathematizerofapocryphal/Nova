"""How rigidly is each displayed site held? GFN-FF MD (ALPB) from each stored global-minimum fold.
For every sequence: 20 ps at T (after 2 ps equilibration), frames every 50 fs. Report
  bb_rmsd   : backbone RMSD to the starting fold (A, after superposition), median over frames
  contact_keep : fraction of the fold's long-range contacts still present, averaged over frames
  site_keep : for each polar multi-group site of the fold, fraction of frames with all three pairwise
              distances < 6.5 A, averaged over sites
Usage: python site_md.py RESFILE TEMP   -> md/<resname>_T<T>.json (incremental)"""
import json, os, sys, re, subprocess, itertools, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
resf, T = sys.argv[1], float(sys.argv[2])
b = os.path.basename(resf)[:-5]
fam, solv, L, seed, tag = re.match(r"(.+?)_(acetonitrile|hexane|cs2|ch2cl2|acetone)_L(\d+)_s(\d+)(.*)", b).groups()
ions = re.match(r"_(\w+?)(\d)x(\d)(?:x(\d))?", tag)
os.environ["FS_IONS"] = (f"{ions.group(1)}+{ions.group(2)}:{ions.group(3)}" + (f":{ions.group(4)}" if ions.group(4) else "")) if ions else ""
import foldscreen as F
import display as D
XTB = F.XTB
out = os.path.join(HERE, "md", f"{b}_T{int(T)}.json"); os.makedirs(os.path.dirname(out), exist_ok=True)
OUT = json.load(open(out)) if os.path.exists(out) else {}


def kabsch_rmsd(P, Q):
    P = P - P.mean(0); Q = Q - Q.mean(0)
    U, S, Vt = np.linalg.svd(P.T @ Q); d = np.sign(np.linalg.det(U @ Vt))
    S[-1] *= d; return float(np.sqrt(max(0.0, ((P ** 2).sum() + (Q ** 2).sum() - 2 * S.sum()) / len(P))))


R = json.load(open(resf))
for q, r in R.items():
    if q in OUT: continue
    t0 = time.time()
    m, bb, _ = F.build(fam, q); X0 = np.array(r["X"]); n = m.GetNumAtoms()
    wd = os.path.join(HERE, "work_md", f"{b}_{q}_T{int(T)}"); os.makedirs(wd, exist_ok=True)
    open(os.path.join(wd, "s.xyz"), "w").write(F.xyz_block(m, X0))
    open(os.path.join(wd, "md.inp"), "w").write(f"$md\n temp={T}\n time=22.0\n dump=50.0\n step=1.0\n hmass=4\n shake=1\n velo=false\n nvt=true\n$end\n")
    env = dict(os.environ, OMP_NUM_THREADS="1", OMP_STACKSIZE="1G")
    chg = F.Chem.GetFormalCharge(m)
    subprocess.run(f"ulimit -s unlimited; {XTB} s.xyz --gfnff --md --input md.inp --alpb {solv} --chrg {chg} > md.out 2>&1",
                   shell=True, cwd=wd, env=env)
    try:
        txt = open(os.path.join(wd, "xtb.trj")).read().split("\n")
    except FileNotFoundError:
        print(fam, q, "MD FAILED", flush=True); continue
    frames = []
    k = 0
    while k + n + 2 <= len(txt):
        frames.append(np.array([[float(v) for v in l.split()[1:4]] for l in txt[k + 2:k + 2 + n]])); k += n + 2
    frames = frames[len(frames) // 11:]            # drop first ~2 ps
    bbi = [i for _, i in bb]
    C0 = F.contacts(X0, bb, len(q), fam.startswith("cyclo_"))
    fa = D.func_atoms(m, bb, q); pol = [f for f in fa if f[1] in "pbs"]
    sites = [t for t in itertools.combinations(pol, 3) if len({f[0] for f in t}) == 3 and
             max(np.linalg.norm(X0[a[2]] - X0[c[2]]) for a, c in itertools.combinations(t, 2)) < 6.5]
    rms, ck, sk = [], [], []
    for Y in frames:
        rms.append(kabsch_rmsd(Y[bbi], X0[bbi]))
        if C0: ck.append(len(F.contacts(Y, bb, len(q), fam.startswith("cyclo_")) & C0) / len(C0))
        if sites: sk.append(np.mean([max(np.linalg.norm(Y[a[2]] - Y[c[2]]) for a, c in itertools.combinations(t, 2)) < 6.5 for t in sites]))
    OUT[q] = dict(n_frames=len(frames), bb_rmsd=float(np.median(rms)), contact_keep=float(np.mean(ck)) if ck else None,
                  n_sites=len(sites), site_keep=float(np.mean(sk)) if sk else None, sec=time.time() - t0)
    json.dump(OUT, open(out, "w"))
    print(fam, q, OUT[q], flush=True)
print("DONE", flush=True)
