"""Cu(II) thiolate/HS- fix (coordinator note 14 Dec). GFN2 let RS- leave Cu(II) (C:Cu2:MeS- donor-M 4.33 A).
Per complex: UKS M06-2X/def2-SVP + IEF-PCM(22.4) geomeTRIC opt, Cu-S restrained at 2.30 A, then released;
M06-2X/def2-TZVP gas + PCM(SVP) single point as in readout.py; Mulliken spin on Cu and donor, <S^2>,
mf.stability(); TPSSh repeat of the single point (also for every reference species, so both dGs are complete).
RRHO: GFN2 Hessian at the DFT geometry (no re-opt; caveat). Also the redox sink species (MeSSMe, HSSH).
Usage: python cu2fix.py [job ...]   one JSON per job in cu2fix/; skips finished ones."""
import json, os, sys, time, re, shutil
import numpy as np
sys.path.insert(0, "/home/user/nova/inorganic")
import readout as R
R.LIGANDS.update({"MeSSMe": ("CSSC", 1, 0), "HSSH": ("SS", 0, 0)})
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "cu2fix"); os.makedirs(OUT, exist_ok=True)
INO = "/home/user/nova/inorganic/readout"


def scf(syms, X, q, upe, xc, basis, pcm, dm0=None, chk=None, shift=0.0, guess=None):
    from pyscf import gto, dft, lib
    lib.num_threads(1)
    mol = gto.M(atom=[(s, x) for s, x in zip(syms, X)], basis=basis, charge=q, spin=upe, verbose=0, max_memory=3000)
    mf = (dft.UKS(mol) if upe else dft.RKS(mol)).density_fit(); mf.xc = xc; mf.conv_tol = 1e-8
    mf.grids.level = 4; mf.max_cycle = 200; mf.level_shift = shift   # shift damps d-shell oscillation; converged E is unchanged
    if pcm:
        mf = mf.PCM(); mf.with_solvent.method = "IEF-PCM"; mf.with_solvent.eps = R.EPS
    if chk:                                                   # SCF checkpoint every cycle (15 Dec)
        mf.chkfile = chk
        if R.chk_ok(chk): mf.init_guess = "chk"
    if shift: mf.max_cycle = 20 if chk and R.chk_ok(chk) else 40   # open d shell: short damped DIIS, then second order (22 Dec)
    if guess and dm0 is None and not (chk and R.chk_ok(chk)) and R.chk_ok(guess): dm0 = mf.init_guess_by_chkfile(guess)
    e = mf.kernel(dm0) if dm0 is not None else mf.kernel()
    if not mf.converged:
        mf.level_shift = 0.0; mf = mf.newton(); mf.max_cycle = 100; e = mf.kernel()
    return mf, float(e)


def spin_info(mf, donor):
    mol = mf.mol; S = mf.get_ovlp(); dma, dmb = mf.make_rdm1()
    ds = (dma - dmb) @ S; sl = mol.aoslice_by_atom()
    sp = [float(np.trace(ds[a[2]:a[3], a[2]:a[3]])) for a in sl]
    s2 = float(mf.spin_square()[0])
    try:
        st = mf.stability(return_status=True); stable = bool(st[2])
    except TypeError:
        mo_i = mf.stability()[0]; stable = bool(np.allclose(np.abs(np.asarray(mo_i)), np.abs(np.asarray(mf.mo_coeff)), atol=1e-4))
    except Exception as ex:
        stable = repr(ex)
    return dict(spin_Cu=sp[0], spin_donor=sp[donor] if donor is not None else None, S2=s2, stable_internal=stable)


def sp_all(syms, X, q, upe, donor, wd=None, g="g"):
    """wd: per-functional results cached in wd/sp_<g>_<xc>.json, SCFs checkpointed to wd/<g>_<xc>_<basis>.chk"""
    out = {}
    for xc, tag in (("m062x", "m06"), ("tpssh", "tpssh")):
        cf = os.path.join(wd, f"sp_{g}_{tag}.json") if wd else None
        if cf and os.path.exists(cf): out.update(json.load(open(cf))); continue
        ck = (lambda b: os.path.join(wd, f"{g}_{tag}_{b}.chk")) if wd else (lambda b: None)
        if wd and upe and syms[0] in ("Fe", "Co"):   # 22 Dec: near-degenerate d states; carry the optimised state through all three SCFs
            _, ep = scf(syms, X, q, upe, xc, "def2-svp", True, chk=ck("pcm"), shift=0.15, guess=os.path.join(wd, ("r" if g == "r" else "f") + "_opt.chk"))
            _, es = scf(syms, X, q, upe, xc, "def2-svp", False, chk=ck("svp"), shift=0.15, guess=ck("pcm"))
            mtz, etz = scf(syms, X, q, upe, xc, "def2-tzvp", False, chk=ck("tz"), shift=0.15, guess=ck("svp"))
        else:
            mtz, etz = scf(syms, X, q, upe, xc, "def2-tzvp", False, chk=ck("tz"))
            _, es = scf(syms, X, q, upe, xc, "def2-svp", False, chk=ck("svp")); _, ep = scf(syms, X, q, upe, xc, "def2-svp", True, chk=ck("pcm"))
        o = {}
        o[f"E_tz_{tag}"] = etz; o[f"dG_pcm_{tag}"] = ep - es; o[f"conv_{tag}"] = bool(mtz.converged)
        if upe: o.update({f"{k}_{tag}": v for k, v in spin_info(mtz, donor).items()})
        if cf: json.dump(o, open(cf, "w"))
        out.update(o)
    return out


def rrho(syms, X, q, upe, wd, g="g"):
    hf = os.path.join(wd, f"rrho_{g}.json")
    if os.path.exists(hf): return tuple(json.load(open(hf)))
    G, n = _rrho(syms, X, q, upe, wd); json.dump([G, n], open(hf, "w")); return G, n


def _rrho(syms, X, q, upe, wd):
    R.wxyz(os.path.join(wd, "d.xyz"), syms, X)
    open(os.path.join(wd, "t.inp"), "w").write(f"$thermo\n temp={R.T:.2f}\n$end\n")
    o = R.xtb(f"d.xyz --hess --input t.inp --chrg {q} --uhf {upe} --alpb acetonitrile --namespace h", wd)
    G = None
    for line in o.splitlines():
        p = line.split()
        if len(p) >= 5 and p[0] == f"{R.T:.2f}": G = float(p[4])
    m = re.search(r"# imaginary freq\.\s+(\d+)", o)
    return G, int(m.group(1)) if m else 0


def dftopt(syms, X, q, upe, cons, wd, tag):
    from pyscf.geomopt.geometric_solver import optimize
    last = os.path.join(wd, f"{tag}_last.npy")               # geometry saved every step; restart continues from it
    if os.path.exists(last): X = np.load(last)
    chk = os.path.join(wd, f"{tag}_opt.chk")
    sh = 0.15 if upe and syms[0] in ("Fe", "Co") else 0.0    # 22 Dec: C:Fe:HS- SCF sat oscillating at 1e-6 Eh for > 1 h
    kw = dict(maxsteps=150, callback=lambda env: np.save(last, env["mol"].atom_coords(unit="Angstrom")) if "mol" in env else None)
    if cons:
        cf = os.path.join(wd, f"{tag}.cons"); open(cf, "w").write(cons); kw["constraints"] = cf
    for k in range(4):                                       # pyscf raises if one step's SCF fails: go on from the last geometry
        if k: X = np.load(last) if os.path.exists(last) else X; sh = 0.15 * (k + 1)
        mf, _ = scf(syms, X, q, upe, "m062x", "def2-svp", True, chk=chk, shift=sh)
        try: mol = optimize(mf, **kw); break
        except RuntimeError as ex:
            print(f"{tag} opt retry {k+1}: {ex}", flush=True)
            if k == 3: raise
    return mol.atom_coords(unit="Angstrom")


def job(name):
    fn = os.path.join(OUT, name.replace(":", "_") + ".json")
    if os.path.exists(fn): return
    t0 = time.time(); wd = os.path.join(OUT, "w_" + name.replace(":", "_")); os.makedirs(wd, exist_ok=True)
    rec = dict(name=name)
    if name.startswith("C:"):                     # DFT-optimised complex
        _, M, lig = name.split(":")
        syms, X, q, upe = R.complex_geom(M, lig)
        donor = None if lig == "NH3" else 1 + R.LIGANDS[lig][1]
        rx = os.path.join(OUT, "restr_" + name.replace(":", "_") + ".npy")      # kept outside wd (REVIEW_14Dec #4)
        if os.path.exists(os.path.join(wd, "restr.npy")) and not os.path.exists(rx): shutil.copy(os.path.join(wd, "restr.npy"), rx)
        Xr = None
        if donor is not None and R.LIGANDS[lig][0].count("S"):
            if not os.path.exists(rx):
                np.save(rx, dftopt(syms, X, q, upe, f"$set\ndistance 1 {donor+1} {2.45 if M == 'Fe' else 2.30}\n", wd, "r"))   # Fe(II) hs-S 2.45
            X = Xr = np.load(rx)
            # single points at the restrained geometry too (keys *_restr), in case the free opt lets Cu-S leave
            rs = os.path.join(OUT, "restrsp_" + name.replace(":", "_") + ".json")
            if not os.path.exists(rs):
                Gr, ni = rrho(syms, Xr, q, upe, wd, "r")
                d = sp_all(syms, Xr, q, upe, donor, wd, "r"); d.update(G_rrho=Gr, nimag_xtb=ni, donor_M_dist=float(np.linalg.norm(Xr[donor] - Xr[0])))
                for t in ("m06", "tpssh"): d[f"G_{t}"] = (d[f"E_tz_{t}"] + d[f"dG_pcm_{t}"] + Gr) * R.HART
                json.dump(d, open(rs, "w"), indent=1)
            rec.update({k + "_restr": v for k, v in json.load(open(rs)).items()})
        fx = os.path.join(wd, "free_done.npy")
        if not os.path.exists(fx): np.save(fx, dftopt(syms, X, q, upe, None, wd, "f"))
        X = np.load(fx)
        if donor is not None: rec["donor_M_dist"] = float(np.linalg.norm(X[donor] - X[0]))
    else:                                          # reference species: reuse readout geometry, or GFN2 opt
        src = os.path.join(INO, name.replace(":", "_") + ".json")
        if os.path.exists(src):
            d = json.load(open(src)); syms, X, q, upe = d["syms"], np.array(d["X"]), d["charge"], d["upe"]
        else:
            R.OUT = wd; R.species(name); d = json.load(open(os.path.join(wd, name.replace(":", "_") + ".json")))
            syms, X, q, upe = d["syms"], np.array(d["X"]), d["charge"], d["upe"]
        donor = None
    G, nimag = rrho(syms, X, q, upe, wd) if len(syms) > 1 else (0.0, 0)
    rec.update(sp_all(syms, X, q, upe, donor, wd), G_rrho=G, nimag_xtb=nimag, charge=q, upe=upe, syms=list(syms),
               X=np.asarray(X).tolist(), sec=time.time() - t0)
    for t in ("m06", "tpssh"): rec[f"G_{t}"] = (rec[f"E_tz_{t}"] + rec[f"dG_pcm_{t}"] + G) * R.HART
    json.dump(rec, open(fn, "w"), indent=1); shutil.rmtree(wd, ignore_errors=True)
    print(f"{name}: done {time.time()-t0:.0f}s", flush=True)


JOBS = ["L:NH3", "L:MeS-", "L:HS-", "L:MeSSMe", "L:HSSH", "C:Cu:NH3", "C:Cu2:NH3", "C:Cu2:HS-", "C:Cu2:MeS-",
        "C:Fe:NH3", "C:Fe:HS-"]   # Fe(II) quintet: same DFT re-opt + spin check (REVIEW_overextension #8)
if __name__ == "__main__":
    for j in (sys.argv[1:] or JOBS):
        if os.path.exists(os.path.join(OUT, j.replace(":", "_") + ".json")): continue
        try: os.mkdir(os.path.join(OUT, "claim_" + j.replace(":", "_")))   # 22 Dec: claims so all slots can share the queue
        except FileExistsError: continue
        try: job(j)
        except Exception as ex: print(f"{j}: FAILED {ex!r}", flush=True)
    print("ALLDONE", flush=True)
