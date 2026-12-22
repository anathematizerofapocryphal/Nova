"""22 Dec: how far below the converged Fe(II)(NH3)6 M06-2X state does its internal instability lead? (SVP gas, DFT geometry)"""
import os, sys, time, numpy as np
import cu2fix as C, readout as R
wd = "cu2fix/w_C_Fe_NH3"; t0 = time.time()
syms, X, q, upe = R.complex_geom("Fe", "NH3"); X = np.load(f"{wd}/free_done.npy")
say = lambda *a: print(f"{time.time()-t0:6.0f}s", *a, flush=True)
mf, e = C.scf(syms, X, q, upe, "m062x", "def2-svp", False, chk="cu2fix/w_C_Fe_NH3/g_m06_svp.chk"); e0 = e
mf.chkfile = "cu2fix/w_C_Fe_NH3/diag.chk"
say("start E", e, mf.converged)
for k in range(4):
    mo, _, ok, _ = mf.stability(return_status=True); say("stable", ok)
    if ok: break
    if not hasattr(mf, "ah_level_shift"): mf = mf.newton(); mf.chkfile = "cu2fix/w_C_Fe_NH3/diag.chk"
    mf.max_cycle = 100; e = float(mf.kernel(mo, mf.mo_occ)); say("followed E", e, "gain kJ/mol", round((e - e0) * 2625.5, 2), mf.converged, "S2", round(mf.spin_square()[0], 4))
say("DIAG END")
