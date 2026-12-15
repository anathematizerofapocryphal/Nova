"""delta and chi in liquid S8 for the S-rich backbone 4-mers, with C5's calibration and its proportional fit
(the one the polymer check picked, ws5-cryo 1cc2c5e). Writes ../delta_srich.md. chi = V_S8[(d1-d2)^2 + 2 l12 d1 d2]/RT."""
import os, json, glob, numpy as np
from common import CALIB, POLY, NA
H = os.path.dirname(os.path.abspath(__file__)); R = 8.314
ld = lambda k: json.load(open(os.path.join(H, "res", f"coh_{k}.json")))
cal = [(k, ld(k)) for k in CALIB if os.path.exists(os.path.join(H, "res", f"coh_{k}.json"))]
Ec = np.array([d["Ecoh_mean"] for _, d in cal]); Vv = np.array([d["V_vdw_A3"] for _, d in cal]) * NA / 1e24
Eexp = np.array([CALIB[k][1] ** 2 * CALIB[k][2] / 1000 for k, _ in cal]); Vexp = np.array([CALIB[k][2] for k, _ in cal])
kp = (Ec @ Eexp) / (Ec @ Ec); kv = (Vexp @ Vv) / (Vv @ Vv)
def delta(d): return np.sqrt(kp * d["Ecoh_mean"] * 1000 / (kv * d["V_vdw_A3"] * NA / 1e24))
T = 400.0; VS = 256.5 / 1.79; dS = np.sqrt((97000 - R * T) / VS)
L = [f"# delta of S-rich backbones (C5 coh protocol, proportional fit kp={kp:.3f}, Vm={kv:.3f} V_vdW)", "",
     f"S8 400 K: delta {dS:.1f}, V {VS:.1f} cm3/mol. Polar backbones read 1.5-2 MPa^0.5 low with this fit (C5 polymer check).", "",
     "| 4-mer | E_coh GFN-FF | delta fit | delta +1.5 (bias-corrected) | chi S8 l12=0 | chi l12=0.02 | frames rejected |", "|---|---|---|---|---|---|---|"]
for f in sorted(glob.glob(os.path.join(H, "res", "coh_*.json"))):
    k = os.path.basename(f)[4:-5]
    if not (k.startswith("srx_") or k.startswith("tet_") or k.startswith("poly_")): continue
    d = json.load(open(f))
    if not d.get("Ecoh_mean"): L.append(f"| {k} | failed | | | | | {d.get('frames_rejected')} |"); continue
    dl = delta(d); dc = dl + (1.5 if not k.startswith("poly_") else 0)
    chi = lambda dd, l: VS * ((dS - dd) ** 2 + 2 * l * dS * dd) / (R * T)
    L.append(f"| {k} | {d['Ecoh_mean']:.0f} | {dl:.1f} | {dc:.1f} | {chi(dc,0):.2f} | {chi(dc,0.02):.2f} | {d['frames_rejected']} |")
L += ["", "Long chains dissolve if chi < 0.5. poly_* rows are C5's validation polymers (no bias correction)."]
open(os.path.join(H, "..", "delta_srich.md"), "w").write("\n".join(L) + "\n"); print("\n".join(L))
