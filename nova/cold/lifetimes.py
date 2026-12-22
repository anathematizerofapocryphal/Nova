"""Effective link lifetime with free base present: tau = ln2 / (k_diss + k_ex [L]), L = the incoming free base (identity exchange unless named).
k_diss = kT/h exp(-dG_diss/RT) (MP2-corrected composite, dative_window); k_ex = kT/h exp(-dG_act/RT) per M per s,
capped at 1e10 (diffusion). dG_act: real TS (exchange.py dG_act_1M) where it exists, else the scan-frame estimate
(hump_tz.py TZVP(+MP2) value where done, otherwise exchange_bulky.py's SVP number, which runs 12-17 kJ/mol too low at Me2O-BF3). Dissociative paths: k_ex = 0.
Writes summary_lifetimes.txt."""
import os, sys, json, glob, math
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import dative_window as W
KB_H, R = 2.08366e10, 8.314462618e-3
D = W.load((os.path.join(HERE, "dative_bulky"),)); WN = W.windows()
TC = {77.0: "N2_77", 94.0: "CH4_94", 111.7: "CH4_111", 184.0: "C2H6_184"}
best = {}
for f in sorted(glob.glob(os.path.join(HERE, "exchange", "*.json"))):
    j = json.load(open(f)); n = j["name"]; add = n.split("_x_")[1].split("@")[0]; nuc = n.split("_x_")[0]
    cond = n.split("@")[1] if "@" in n else TC.get(round(j["T"], 1))
    g, src = (j["dG_act_1M"], "TS") if "dG_act_1M" in j and ": 1 imaginary" in str(j.get("dft_hessian")) else (j.get("dG_act_est_1M"), "scan est") if "dG_act_est_1M" in j else (None, "dissociative")
    pe = [r["dE_svp"] for r in j.get("profile", []) if "dE_svp" in r]
    if src == "dissociative" and pe and max(pe) < 0:     # whole path below L + A-L: stable 5-coordinate adduct, no barrier
        g, src = 0.0, "barrierless"
    tz = os.path.join(HERE, "exchange", f"tz_{n.replace('est_', '')}.txt")     # hump_tz.py: basis-set (and MP2, mean of with/without CP) correction
    if src != "TS" and os.path.exists(tz):
        z = json.load(open(tz)); val = lambda d: (d["dG_ex_mp2cp"] + d["dG_ex_mp2nocp"]) / 2 if "dG_ex_mp2cp" in d else d["dG_ex_b3tz"]
        g = max(0.0, val(z["top"]), val(z["sym"])); src = "TZ+MP2" if any("dG_ex_mp2cp" in z[t] for t in ("top", "sym")) else "TZ"
        if g == 0.0: src += " none"
    if (nuc, add, cond) not in best or src == "TS":
        best[(nuc, add, cond)] = (g, src, j.get("mechanism", ""))
out = ["free base L, link   solvent      dG_diss  dG_ex(src)          tau_diss      tau@1mM       tau@1M    [years]"]
for (nuc, add, cond), (g, src, mech) in sorted(best.items(), key=lambda t: (t[0][2], t[0][1])):
    b, a = add.split("-", 1); T = W.Dv.COND[cond][0]; gd = W.dG_diss(D, a, b, cond, add)
    if gd is None:
        continue
    kd = KB_H * T * math.exp(-gd / (R * T)); kx = 0.0 if g is None else min(KB_H * T * math.exp(-g / (R * T)), 1e10)
    tau = lambda L: math.log(2) / (kd + kx * L) / 3.156e7
    gs = "  -  " if g is None else f"{g:5.1f}"
    out.append(f"{nuc + ', ' + add:18s} {W.SOLV[cond]:11s} {gd:6.1f}   {gs} ({src:9s})   {tau(0):10.2e}  {tau(1e-3):10.2e}  {tau(1.0):10.2e}")
out.append("windows: " + "; ".join(f"{W.SOLV[c]} {w['floor_slow']:.0f}-{w['ceil_perm']:.0f}" for c, w in WN.items()))
open(os.path.join(HERE, "summary_lifetimes.txt"), "w").write("\n".join(out) + "\n"); print("\n".join(out))
