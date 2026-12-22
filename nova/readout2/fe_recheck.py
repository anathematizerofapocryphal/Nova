"""22 Dec: redo the DFT energies of finished Fe(II)/Co(II) rows (inorganic/readout) in one consistent, lowest-found d state.
Independent SCFs can land in different near-degenerate d states (C:Fe:NH3: TZ was 3.1 kJ/mol too high, gas and PCM in different states).
Three PCM(def2-SVP) starts (default, beta HOMO swapped with LUMO / LUMO+1); the lowest is carried to gas SVP and TZ. Out: fe_recheck/<name>.json"""
import json, os, glob, sys, time, shutil, numpy as np
import cu2fix as C, readout as R
OUT = "fe_recheck"; os.makedirs(OUT, exist_ok=True)


def run(src):
    n = os.path.basename(src)[:-5]; fn = f"{OUT}/{n}.json"; t0 = time.time()
    if os.path.exists(fn): return
    try: os.mkdir(f"{OUT}/claim_{n}")
    except FileExistsError: return
    d = json.load(open(src)); a = (d["syms"], np.array(d["X"]), d["charge"], d["upe"], "m062x"); wd = f"{OUT}/w_{n}"; os.makedirs(wd, exist_ok=True)
    mf, e = C.scf(*a, "def2-svp", True, chk=f"{wd}/p0.chk", shift=0.15); E = [e]; best = f"{wd}/p0.chk"
    no = mf.nelec[1]
    for k in (1, 2):
        occ = np.array(mf.mo_occ); occ[1][no - 1] = 0; occ[1][no - 1 + k] = 1
        m2, e2 = C.scf(*a, "def2-svp", True, dm0=mf.make_rdm1(mf.mo_coeff, occ), chk=f"{wd}/p{k}.chk", shift=0.15)
        if m2.converged and e2 < min(E) - 1e-7: best = f"{wd}/p{k}.chk"
        E.append(e2)
    ep = min(E) if best != f"{wd}/p0.chk" else E[0]
    m1, es = C.scf(*a, "def2-svp", False, chk=f"{wd}/svp.chk", shift=0.15, guess=best)
    m3, et = C.scf(*a, "def2-tzvp", False, chk=f"{wd}/tz.chk", shift=0.15, guess=f"{wd}/svp.chk")
    G = (et + ep - es + d["G_rrho"]) * R.HART
    r = dict(name=d["name"], E_pcm_starts=E, E_tz=et, dG_pcm=ep - es, conv=bool(m1.converged and m3.converged), S2=float(m3.spin_square()[0]), G_rrho=d["G_rrho"],
             G=G, G_old=d["G"], dG_vs_old=G - d["G"], sec=time.time() - t0)
    json.dump(r, open(fn, "w"), indent=1); shutil.rmtree(wd, ignore_errors=True); print(f"{n}: recheck done, G {G - d['G']:+.1f} kJ/mol vs old", flush=True)


for f in sys.argv[1:] or sorted(glob.glob(os.path.join(R.OUT, "C_Fe_*.json")) + glob.glob(os.path.join(R.OUT, "C_Co_*.json")), key=lambda f: "NH3" not in f):
    try: run(f)
    except Exception as ex: print(f"{f}: recheck FAILED {ex!r}", flush=True)
