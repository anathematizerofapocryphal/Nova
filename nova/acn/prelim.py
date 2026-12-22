"""Early dG_act at a converged TS, before the long DFT Hessian: same energies as ts_opt.run, xTB mode check only. Not a final result."""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import numpy as np, ts_opt as T, barrier as B
n = sys.argv[1]; w = os.environ.get("PRELIM_DIR") or f"{B.HERE}/work_tsopt/{n}"; p = f"{w}/prelim"; os.makedirs(p, exist_ok=True); B.CHARGE = T.total_charge(n); G0 = T.separated_G(n)
sy, X, _ = B.read_xyz(w + "/ts_conv.xyz"); print(n, T.path_check(n, sy, X), flush=True)
B.SOLV = " --alpb acetonitrile" if B.REACTIONS[n][2].startswith(("sn2:", "elim:", "e2:", "h2:", "cyc:", "ret:", "frag:")) else ""; H = T.xtb_hess(sy, X, p); print("xTB modes", T.n_imag(sy, X, H), T.downhill(n, sy, X, H, p), flush=True); B.SOLV = ""
B.write_xyz(p + "/ts.xyz", sy, X); g, _ = B.g_rrho(p, "ts.xyz", "h"); d = B.dft_points(sy, X, B.EPS_NH3)
dG = (d["E_tz"] + d["E_d3"] + d["dG_pcm"] + g) * B.H2KJ + B.R * B.T * math.log(0.0831446 * B.T) - G0
print(f"PRELIMINARY dG_act {dG:.1f} kJ/mol (1 M solutes, liquid NH3, 240 K)", flush=True); json.dump(dict(PRELIMINARY_dG_kJ=dG, parts=d, G_rrho=g), open(p + "/prelim.json", "w"))
