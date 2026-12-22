"""22 Dec: Fe(II)(NH3)6 M06-2X/def2-TZVP from the STABLE def2-SVP orbitals, against the unstable TZ state in sp_g_m06.json"""
import json, os, time, numpy as np
import cu2fix as C, readout as R
from pyscf import gto, dft
wd = "cu2fix/w_C_Fe_NH3"; t0 = time.time(); say = lambda *a: print(f"{time.time()-t0:6.0f}s", *a, flush=True)
syms, X, q, upe = R.complex_geom("Fe", "NH3"); X = np.load(f"{wd}/free_done.npy"); ref = json.load(open(f"{wd}/sp_g_m06.json"))["E_tz_m06"]
mol = gto.M(atom=list(zip(syms, X)), basis="def2-tzvp", charge=q, spin=upe, verbose=0, max_memory=3000)
mf = dft.UKS(mol).density_fit(); mf.xc = "m062x"; mf.conv_tol = 1e-8; mf.grids.level = 4; mf.max_cycle = 25; mf.level_shift = 0.15
dm = mf.init_guess_by_chkfile(f"{wd}/g_m06_svp.chk"); mf.chkfile = f"{wd}/diag2_tz.chk"
e = mf.kernel(dm); say("DIIS", e, mf.converged, "vs old kJ/mol", round((e - ref) * 2625.5, 2))
if not mf.converged:
    mf.level_shift = 0; mf = mf.newton(); mf.max_cycle = 100; e = mf.kernel()
say("TZ from SVP", e, mf.converged, "vs old kJ/mol", round((e - ref) * 2625.5, 2), "S2", mf.spin_square()[0])
for tag, f in (("old TZ", "g_m06_tz"), ("new TZ", "diag2_tz"), ("SVP gas", "g_m06_svp"), ("SVP pcm", "g_m06_pcm"), ("SVP opt", "f_opt")):   # shape of the beta d electron
    from pyscf.lib import chkfile
    m = chkfile.load_mol(f"{wd}/{f}.chk"); d = chkfile.load(f"{wd}/{f}.chk", "scf"); c, o = d["mo_coeff"], d["mo_occ"]; S = m.intor("int1e_ovlp")
    w, v = np.linalg.eigh(S); h = v * np.sqrt(w) @ v.T; Db = h @ (c[1] * o[1]) @ c[1].T @ h; lab = m.ao_labels(fmt=False)
    say(tag, "beta 3d:", {k: round(sum(Db[i, i] for i, l in enumerate(lab) if l[0] == 0 and l[2] == "3d" and l[3] == k), 2) for k in ("xy", "yz", "z^2", "xz", "x2-y2")})
say("DIAG END")
