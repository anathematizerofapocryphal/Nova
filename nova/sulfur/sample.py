"""Round-3 fix: MD-based sampling for the amine/S8 cluster species, whose single RDKit start relaxed to arbitrary
structures. Per species: GFN2/ALPB(CS2) MD at 400 K (20 ps, wall sphere, dump every 500 fs = 40 frames), optimise
every frame, keep the lowest, then rerun ohess at 400 and 500 K in calc_<T>K/<name>/ (old output kept as
xtb_single.out). Records the proton/N-S connectivity of the kept minimum in sample.json. Usage: python sample.py NPROC"""
import os, sys, re, json, glob, shutil, subprocess, numpy as np
from multiprocessing import Pool
import sref
H = os.path.dirname(os.path.abspath(__file__)); XTB = sref.XTB
NAMES = ["Me3N+S8-", "Me2NS8H", "[Me2NH2+][Me2NS8-]", "Me2NH.[Me2NH2+][Me2NS8-]", "[MeNH3+][MeNHS8-]"]
ENV = dict(os.environ, OMP_NUM_THREADS="1", OMP_STACKSIZE="1G")
def safe(n): return re.sub(r"[^A-Za-z0-9_.=()-]", "_", n)
def xtb(wd, args, inp=None):
    if inp: open(os.path.join(wd, "x.inp"), "w").write(inp); args += " --input x.inp"
    subprocess.run(f"ulimit -s unlimited; {XTB} {args} > out.log 2>&1", shell=True, cwd=wd, env=ENV)
    t = open(os.path.join(wd, "out.log")).read(); e = re.findall(r"TOTAL ENERGY\s+(-?\d+\.\d+)", t)
    return float(e[-1]) if e else None
def frames(p, n):
    L = open(p).read().split("\n"); out = []
    for i in range(0, len(L) - n - 1, n + 2):
        if L[i].strip(): out.append(L[i + 2:i + 2 + n])
    return out
def one(name):
    smi, uhf = sref.spin(sref.MOLS[name]); chg = sref.chg_of(smi)
    w = os.path.join(H, "sample", safe(name)); os.makedirs(w, exist_ok=True); res = os.path.join(w, "best.json")
    if os.path.exists(res): return json.load(open(res))
    src = os.path.join(H, "calc_400K", safe(name), "xtbopt.xyz"); shutil.copy(src, os.path.join(w, "start.xyz"))
    n = int(open(src).readline())
    if not os.path.exists(os.path.join(w, "xtb.trj")) or len(frames(os.path.join(w, "xtb.trj"), n)) < 40:
        xtb(w, f"start.xyz --gfn 2 --alpb cs2 --chrg {chg} --uhf {uhf} --md",
            "$md\n temp=400\n time=20.0\n dump=500.0\n step=1.0\n shake=0\n hmass=2\n$end\n$wall\n potential=logfermi\n sphere: auto, all\n$end\n")
    best = None
    for k, F in enumerate(frames(os.path.join(w, "xtb.trj"), n)):
        fd = os.path.join(w, f"f{k:02d}"); os.makedirs(fd, exist_ok=True)
        if not os.path.exists(os.path.join(fd, "xtbopt.xyz")):
            open(os.path.join(fd, "s.xyz"), "w").write(f"{n}\n\n" + "\n".join(F) + "\n")
            xtb(fd, f"s.xyz --gfn 2 --alpb cs2 --chrg {chg} --uhf {uhf} --opt tight")
        t = open(os.path.join(fd, "out.log")).read() if os.path.exists(os.path.join(fd, "out.log")) else ""
        e = re.findall(r"TOTAL ENERGY\s+(-?\d+\.\d+)", t)
        if e and os.path.exists(os.path.join(fd, "xtbopt.xyz")) and (best is None or float(e[-1]) < best[0]): best = (float(e[-1]), fd)
    for T in (400, 500):
        d = os.path.join(H, f"calc_{T}K", safe(name))
        if os.path.exists(os.path.join(d, "xtb.out")) and not os.path.exists(os.path.join(d, "xtb_single.out")):
            shutil.copy(os.path.join(d, "xtb.out"), os.path.join(d, "xtb_single.out"))
        shutil.copy(os.path.join(best[1], "xtbopt.xyz"), os.path.join(d, "in.xyz"))
        open(os.path.join(d, "x.inp"), "w").write(f"$thermo\n temp={T}\n$end\n")
        subprocess.run(f"ulimit -s unlimited; {XTB} in.xyz --ohess vtight --gfn 2 --alpb cs2 --chrg {chg} --uhf {uhf} --input x.inp > xtb.out 2>&1",
                       shell=True, cwd=d, env=ENV)
    L = open(os.path.join(best[1], "xtbopt.xyz")).read().split("\n")[2:2 + n]
    S = [l.split()[0] for l in L]; X = np.array([[float(v) for v in l.split()[1:4]] for l in L])
    D = np.linalg.norm(X[:, None] - X[None], axis=2)
    conn = dict(NH=int(sum(1 for i in range(n) for j in range(n) if S[i] == "H" and S[j] == "N" and D[i, j] < 1.15)),
                SH=int(sum(1 for i in range(n) for j in range(n) if S[i] == "H" and S[j] == "S" and D[i, j] < 1.5)),
                NS=sorted(round(float(D[i, j]), 2) for i in range(n) for j in range(n) if S[i] == "N" and S[j] == "S" and D[i, j] < 2.4),
                SS=sorted(round(float(D[i, j]), 2) for i in range(n) for j in range(i + 1, n) if S[i] == S[j] == "S" and D[i, j] < 2.7))
    r = dict(name=name, E_best=best[0], frame=os.path.basename(best[1]), connectivity=conn); json.dump(r, open(res, "w"), indent=1)
    return r
if __name__ == "__main__":
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 4) as p: out = p.map(one, NAMES)
    json.dump(out, open(os.path.join(H, "sample.json"), "w"), indent=1)
    for nm in NAMES:   # stale DFT single points (old geometries) must be redone
        f = os.path.join(H, "dft", safe(nm) + ".json")
        if os.path.exists(f): os.remove(f)
