"""C10 (15 Dec): DFT re-optimisation of the readout2 species whose GFN2 geometry failed (RESULTS.md 2b), cu2fix-style.
Per complex: RKS M06-2X/def2-SVP + IEF-PCM(eps of the solvent) geomeTRIC opt from the readout2 start geometry
(SO2 eta1-O as built), no restraints; then the readout2 single point (M06-2X/def2-TZVP gas + PCM from SVP, R.dft) and
RRHO from a GFN2 Hessian at the DFT geometry (solvent T, ALPB stand-in; no re-opt, so small imaginaries are expected).
All metals here are closed shell (Mg, Zn, Ca, Cu(I)), so no spin/TPSSh step. Free ligands and solvent keep their
readout2 values (out/L_*.json), which use the same single-point protocol.
Extra job C:SO2:Mg:S:k2 = Mg(SO2)6 with ligand 0 started kappa2-O,O (start-geometry bias test).
Checkpoints in out_dft/w_*: SCF *.chk every cycle, geometry every opt step (opt_last.npy), finished stages.
Usage: python reopt2.py [job ...]   (claims like readout2.py; one copy per core; JSON per species in out_dft/)"""
import json, os, sys, time, re, shutil
import numpy as np
sys.path.insert(0, "/home/user/nova/inorganic"); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import readout as R
import readout2 as r2
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "out_dft"); os.makedirs(OUT, exist_ok=True)

# Set cut by the coordinator (15 Dec 12:44): keep Zn in SO2 and Mg-HS-/MeS- in H2S (likely readers). SO2-Ca/Mg (incl. the
# k2 test) and H2S-Ca are dropped and reported as VOID-untested. The k2 start builder is kept in start() for later use.
SO2 = [f"C:SO2:Zn:{L}" for L in ("S", "acetate", "imidazole", "AcOH")]
H2S = ["C:H2S:Mg:S", "C:H2S:Mg:HS-", "C:H2S:Mg:MeS-"]
# C10 22 Dec: GFN2 fused K:SO2:- into an S2O2 ring (+119 kJ/mol vs 2 SO2), so the SO2 cluster-continuum numbers were wrong.
# Both SO2 clusters are redone here from the 3 readout2 start geometries (:s0-:s2); analyze2 takes the lowest G.
KSO2 = [f"K:SO2:{L}:s{i}" for L in ("-", "acetate") for i in range(3)]


def start(name):
    p = name.split(":"); base = ":".join(p[:4])
    if p[0] == "K":
        i = int(p[3][1:]); S, Xs, q, upe, solv = r2.geom(":".join(p[:3])); return S[i], np.array(Xs[i], float), q, upe, solv
    S, Xs, q, upe, solv = r2.geom(base); s, X = S[0], np.array(Xs[0], float)
    if len(p) > 4 and p[4] == "k2":                       # ligand 0 (atoms 1-3: O,S,O) turned to chelate kappa2-O,O
        O1, Sx, O2 = X[1].copy(), X[2].copy(), X[3].copy(); m = (O1 + O2) / 2
        dv = m / np.linalg.norm(m); half = np.linalg.norm(O1 - O2) / 2
        u = (Sx - m) / np.linalg.norm(Sx - m); Rm = R.rot_to(u, dv)
        F = (Rm @ (np.array([O1, Sx, O2]) - m).T).T + dv * np.sqrt(max(2.15 ** 2 - half ** 2, 1.0))
        X[1:4] = F
    return s, X, q, upe, solv


def scf_opt(s, X, q, chk):
    from pyscf import gto, dft, lib
    lib.num_threads(1)
    mol = gto.M(atom=[(a, x) for a, x in zip(s, X)], basis="def2-svp", charge=q, spin=0, verbose=0, max_memory=3000)
    mf = dft.RKS(mol).density_fit(); mf.xc = "m062x"; mf.conv_tol = 1e-8; mf.grids.level = 3; mf.max_cycle = 200   # grid 3 for the opt only
    mf = mf.PCM(); mf.with_solvent.method = "IEF-PCM"; mf.with_solvent.eps = R.EPS
    mf.chkfile = chk
    if os.path.exists(chk): mf.init_guess = "chk"
    mf.kernel()
    if not mf.converged: mf = mf.newton(); mf.kernel()
    return mf


def dftopt(s, X, q, wd):
    from pyscf.geomopt.geometric_solver import optimize
    last = os.path.join(wd, "opt_last.npy"); nf = os.path.join(wd, "opt_steps.json")
    if os.path.exists(last): X = np.load(last)
    n = [json.load(open(nf)) if os.path.exists(nf) else 0]
    def cb(env):
        if "mol" in env:
            np.save(last, env["mol"].atom_coords(unit="Angstrom")); n[0] += 1; json.dump(n[0], open(nf, "w"))
    mf = scf_opt(s, X, q, os.path.join(wd, "opt.chk"))
    # GAU_LOOSE criteria (C10, 15 Dec 12:40: GAU took >70 steps on floppy M-SH2/M-OSO2 surfaces); energies come from the
    # TZVP single point afterwards. assert_convergence=False: an unconverged opt keeps its last geometry (opt_conv=None).
    loose = dict(convergence_energy=1e-6, convergence_grms=1.7e-3, convergence_gmax=2.5e-3, convergence_drms=6.7e-3,
                 convergence_dmax=1e-2)
    mol = optimize(mf, maxsteps=max(200 - n[0], 40), callback=cb, assert_convergence=False, **loose)
    conv = None
    return mol.atom_coords(unit="Angstrom"), conv, n[0]


def _has_rc():
    import inspect
    from pyscf.geomopt import geometric_solver as g
    return "return_conv" in inspect.signature(g.optimize).parameters


def job(name):
    fn = os.path.join(OUT, name.replace(":", "_") + ".json")
    if os.path.exists(fn): return
    t0 = time.time(); wd = os.path.join(OUT, "w_" + name.replace(":", "_")); os.makedirs(wd, exist_ok=True)
    s, X, q, upe, solv = start(name)
    eps, T, alpb = r2.SOLV[solv][1], r2.SOLV[solv][2], r2.SOLV[solv][3]; R.EPS = eps
    fx = os.path.join(wd, "opt_done.json")
    if not os.path.exists(fx):
        Xo, conv, nst = dftopt(s, X, q, wd)
        json.dump(dict(X=np.asarray(Xo).tolist(), conv=None if conv is None else bool(conv), steps=nst), open(fx, "w"))
    od = json.load(open(fx)); X = np.array(od["X"])
    hf = os.path.join(wd, "rrho.json")
    if not os.path.exists(hf):
        R.wxyz(os.path.join(wd, "d.xyz"), s, X)
        open(os.path.join(wd, "t.inp"), "w").write(f"$thermo\n temp={T:.2f}\n$end\n")
        o = R.xtb(f"d.xyz --hess --input t.inp --chrg {q} --uhf {upe} --alpb {alpb} --namespace h", wd)
        G = None
        for line in o.splitlines():
            pp = line.split()
            if len(pp) >= 5 and pp[0] == f"{T:.2f}": G = float(pp[4])
        m = re.search(r"# imaginary freq\.\s+(\d+)", o)
        json.dump([G, int(m.group(1)) if m else 0], open(hf, "w"))
    G, nimag = json.load(open(hf))
    lig = name.split(":")[3]; bound = None; isK = name.startswith("K:")
    if lig != "S" and not isK:
        d = R.LIGANDS[lig][1]; bound = float(np.linalg.norm(X[1 + d] - X[0]))
    rr = np.linalg.norm(X[1:] - X[0], axis=1)
    cn_now = None if isK else int(sum((rr < 2.9) & np.array([a not in ("H", "C") for a in s[1:]])))
    e = R.dft(s, X, q, upe, wd)
    Gr = G if G is not None else float("nan")
    json.dump(dict(name=name, method="DFT-opt M06-2X/SVP+PCM", solvent=solv, T=T, eps=eps, charge=q, upe=upe,
                   nimag=nimag, opt_conv=od["conv"], opt_steps=od["steps"], donor_M_dist=bound, cn_now=cn_now,
                   G_rrho=Gr, **e, G=(e["E_tz"] + e["dG_pcm"] + Gr) * R.HART, sec=time.time() - t0, syms=s,
                   X=np.asarray(X).tolist()), open(fn, "w"), indent=1)
    shutil.rmtree(wd, ignore_errors=True)
    print(f"{name}: done {time.time()-t0:.0f}s opt_conv={od['conv']} steps={od['steps']} nimag={nimag} dM={bound} CN={cn_now}", flush=True)


def size(name):
    return len(start(name)[0])


if __name__ == "__main__":
    J = sys.argv[1:] or sorted(SO2 + H2S + KSO2, key=size)          # smallest first
    for j in J:
        if os.path.exists(os.path.join(OUT, j.replace(":", "_") + ".json")): continue
        cl = os.path.join(OUT, "claim_" + j.replace(":", "_"))
        try: os.mkdir(cl)
        except FileExistsError:                              # take over claims of dead slots (as readout2.py)
            try: pid = int(open(os.path.join(cl, "pid")).read()); os.kill(pid, 0); continue
            except ProcessLookupError: pass
            except Exception: continue
            try: os.rename(cl, cl + f".stale{os.getpid()}"); os.mkdir(cl)
            except OSError: continue
            shutil.rmtree(cl + f".stale{os.getpid()}", ignore_errors=True)
        open(os.path.join(cl, "pid"), "w").write(str(os.getpid()))
        try: job(j)
        except Exception as ex: print(f"{j}: FAILED {ex!r}", flush=True)
    print("ALLDONE", flush=True)
