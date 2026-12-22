"""Step 3b of the H2SO4 calibration (coordinator protocol): the xTB-geometry calibration failed (max |err| 110
kJ/mol), so re-optimise every calibration cluster ONCE at B3LYP-D3BJ/def2-SVP + IEF-PCM(eps 100) with geomeTRIC, then
the same TZVP + PCM single points, then re-test.  RRHO stays the GFN2 value from the xTB geometry (stated caveat).
Checkpoints: geomeTRIC writes every step to <id>_optim.xyz and a restart continues from its last frame; SCF chkfile.
Usage: python prot2_reopt.py opt|dft|report"""
import os, sys, json, shutil
import numpy as np
import prot2 as Q

SRC = Q.OUT; DST = os.path.join(Q.HERE, "prot2_svp"); WK = os.path.join(Q.HERE, "work", "prot2_svp")
os.makedirs(DST, exist_ok=True); os.makedirs(WK, exist_ok=True)


def opt_task(key):
    from pyscf import gto, dft, lib
    from pyscf.geomopt.geometric_solver import kernel
    lib.num_threads(1)
    out = os.path.join(DST, Q.cid(key) + ".json")
    if os.path.exists(out):
        return key + " cached"
    d = json.load(open(os.path.join(SRC, Q.cid(key) + ".json")))
    L = d["xyz"].strip().splitlines()[2:]
    pre = os.path.join(WK, Q.cid(key)); traj = pre + "_optim.xyz"
    k = 0
    while os.path.exists(f"{traj}.part{k}"):
        k += 1
    if os.path.exists(traj):
        os.rename(traj, f"{traj}.part{k}"); k += 1
    if k:                                          # resume from the last saved step
        T = open(f"{traj}.part{k-1}").read().strip().splitlines(); n = int(T[0]); L = T[-n:]
    mol = gto.M(atom="\n".join(l for l in L), basis="def2-svp", charge=d["charge"], verbose=0)
    mf = dft.RKS(mol).density_fit(); mf.xc = "b3lyp"; mf.disp = "d3bj"; mf.conv_tol = 1e-9; mf.max_cycle = 200
    mf.chkfile = pre + ".chk"
    if os.path.exists(mf.chkfile):
        mf.init_guess = "chk"
    mf = mf.PCM(); mf.with_solvent.method = "IEF-PCM"; mf.with_solvent.eps = Q.P.EPS
    ok, m2 = kernel(mf, maxsteps=150, prefix=pre)
    if not ok:
        raise RuntimeError("not converged in 150 steps (a retry resumes)")
    X = m2.atom_coords(unit="Angstrom"); els = [m2.atom_symbol(i) for i in range(m2.natm)]
    n, c = key.split("|"); smi = Q.CAL[n][1 if c == "+" else 0]
    _, _, site = Q.P.frag(smi, 1)
    h_ok = Q.nH_at(els, X, site) == (Q.nH_at(*Q.build(smi, c == "+", 200)[:2], site))
    nd = {"key": key, "charge": d["charge"], "G_rrho": d["G_rrho"], "geom": "B3LYP-D3BJ/def2-SVP+PCM",
          "site_protonation_unchanged": bool(h_ok),
          "xyz": f"{len(els)}\n\n" + "".join(f"{e} {a:.6f} {b:.6f} {z:.6f}\n" for e, (a, b, z) in zip(els, X))}
    json.dump(nd, open(out, "w")); return f"{key} opt done, site ok {h_ok}"


if __name__ == "__main__":
    Q.OUT = DST
    mode = sys.argv[1]
    keys = sorted(Q.KEYS, key=lambda k: len(Q.CAL[k.split("|")[0]][0]))
    if mode == "report":
        Q.report(); shutil.move(os.path.join(Q.HERE, "prot2_calib.json"), os.path.join(Q.HERE, "prot2_calib_svp.json")); sys.exit()
    from claim import claim, release
    fails = 0
    for k in keys:
        lk = claim(mode + "_" + Q.cid(k))          # lanes share the list; a key held by a live lane is skipped
        if lk is None:
            print("held", k, flush=True); continue
        try:
            print(opt_task(k) if mode == "opt" else Q.dft_task(k), flush=True)
        except Exception as e:
            fails += 1; print("FAIL", k, repr(e)[:200], flush=True)
        finally:
            release(lk)
    sys.exit(1 if fails else 0)
