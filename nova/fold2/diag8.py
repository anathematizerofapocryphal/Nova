"""Container 8 sampler diagnostic (16 Dec): why does pipe2's GFN-FF/ALPB metadynamics break the mPE control?
Same start (first intact conformer of Container 1's mPE r0 opt_1), 8 pieces x 25 ps each (run 1, 4 pieces, cut by a container restart: diag8_run1.log), pipe2 bias cycle, acetonitrile.
  A  baseline: kpush = f*1e-3*Nat, dt 1.0 fs          (what pipe2 does)
  B  capped:   kpush = f*1e-3*min(Nat,100), dt 1.0 fs  (coordinator's idea: bias not growing with size)
  C  baseline kpush, dt 0.5 fs                         (integrator)
  D  no bias (kpush 1e-6), dt 1.0 fs                   (does plain GFN-FF MD break it?)
Per piece: frames, frames passing fs.topo_ok, first broken frame (ps), xtb exit note. A broken piece restarts the next one
from the last intact frame with fresh velocities. Writes diag8.json and, when all are done, ~/WAKE."""
import os, sys, json, gzip, shutil, subprocess, multiprocessing as mp, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ctrl, pipe2 as pp
fs = pp.fs
START = "/tmp/claude-0/s/238311045798/scratchpad/mpe_opt1.xyz.gz"
V = {"A": (1.0, None, 1.0), "B": (1.0, 100, 1.0), "C": (1.0, None, 0.5), "D": (0.0, None, 1.0)}
NP, PPS = 8, 25.0
def one(v):
    scale, cap, dt = V[v]; m, bb, smi = fs.build("mPE", "t" * 12); nat = m.GetNumAtoms()
    wd = os.path.join(pp.WORK, "diag8", v); shutil.rmtree(wd, ignore_errors=True); os.makedirs(wd)
    first = gzip.open(START, "rt").read().split("\n")[:nat + 2]
    open(os.path.join(wd, "cur.xyz"), "w").write("\n".join(first) + "\n")
    out = []; rst = False
    for k in range(1, NP + 1):
        f, a = pp.BIAS[(k - 1) % len(pp.BIAS)]; kp = max(scale * f * 1e-3 * (min(nat, cap) if cap else nat), 1e-6)
        md = os.path.join(wd, "md"); shutil.rmtree(md, ignore_errors=True); os.makedirs(md)
        shutil.copy(os.path.join(wd, "cur.xyz"), md)
        if rst: shutil.copy(os.path.join(wd, "mdrestart"), md)
        open(os.path.join(md, "md.inp"), "w").write(
            f"$md\n time={PPS}\n temp=300.0\n step={dt}\n shake=0\n hmass=4\n dump=250.0\n restart={'true' if rst else 'false'}\n"
            f"$metadyn\n save=10\n kpush={kp:.4f}\n alp={a}\n$end\n")
        t0 = time.time(); pp.sh([pp.XTB, "cur.xyz", "--gfnff", "--alpb", "acetonitrile", "--input", "md.inp", "--metadyn"], md, "md.log")
        log = open(os.path.join(md, "md.log")).read()
        note = "unstable" if "MD is unstable" in log else "thermostat" if "thermostating problem" in log else \
               "no-bond-partner" if "no bond partners" in log else "ok"
        fr = pp.frames(os.path.join(md, "xtb.trj")) if os.path.exists(os.path.join(md, "xtb.trj")) else []
        ok = [fs.topo_ok(m, np.array([[float(c) for c in l.split()[1:4]] for l in x[2:2 + nat]])) for x in fr]
        nb = ok.index(False) if False in ok else None
        good = fr[:nb] if nb is not None else fr
        out.append({"piece": k, "kpush": round(kp, 4), "frames": len(fr), "intact": sum(ok),
                    "first_broken_ps": None if nb is None else nb * 0.25, "xtb": note, "min": round((time.time() - t0) / 60, 1)})
        print(time.strftime("%H:%M"), v, out[-1], flush=True)
        if not good: break
        open(os.path.join(wd, "cur.xyz"), "w").write("\n".join(good[-1]) + "\n")
        rst = nb is None and len(fr) >= 0.95 * PPS / 0.25 and os.path.exists(os.path.join(md, "mdrestart"))
        if rst: shutil.copy(os.path.join(md, "mdrestart"), wd)
    return v, out
if __name__ == "__main__":
    os.environ["OPENBLAS_CORETYPE"] = "Haswell"
    with mp.Pool(4) as p: R = dict(p.map(one, sorted(V)))
    json.dump(R, open(os.path.join(pp.HERE, "diag8.json"), "w"), indent=1)
    open(os.path.expanduser("~/WAKE"), "w").write(time.strftime("%d.%H:%M") + " diag8 done: read nova/fold2/diag8.json\n")
