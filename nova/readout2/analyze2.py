"""WS3 analysis: (1) Cu(I)/Cu(II) redox switch in NH3, (2) readout dG per solvent (bare PCM and cluster-continuum),
(3) processive reader speed/error per solvent via translation/processive.py.  Usage: python analyze2.py > analysis.txt"""
import json, os, sys, itertools
import numpy as np
sys.path.insert(0, "/home/user/nova/translation")
import processive as P
sys.path.insert(0, HERE_ := os.path.dirname(os.path.abspath(__file__)))
from readout2 import PLAN, FORMAL
HERE = os.path.dirname(os.path.abspath(__file__)); R_ = 8.314462618e-3; F = 96.485
SOLV = {"H2S": (9.3, 200.0, 28.0), "SO2": (15.0, 240.0, 23.0), "HF": (84.0, 273.0, 50.0)}   # H2SO4 dropped (REVIEW_14Dec)
METALS = ["Mg", "Zn", "Cu", "Ca"]; LETTERS = ["acetate", "MeS-", "imidazole", "HS-", "AcOH", "MeSH"]
ANIONS = ["acetate", "MeS-", "HS-"]; K = 2
CN0 = {"Mg": 6, "Zn": 4, "Cu": 2, "Ca": 6}   # nominal CN of the readout2 parents (inorganic/readout METALS)


def G(d, name):
    fn = os.path.join(d, name.replace(":", "_") + ".json")
    if not os.path.exists(fn): return None
    j = json.load(open(fn))
    dft = (j.get("method") or "").startswith("DFT")         # out_dft/ (reopt2): ligand loss there is chemistry, not a broken geometry
    if (j.get("donor_M_dist") or 0) > 3.0: return "LABILE" if dft else "UNBOUND"
    if j.get("solvent") and j["name"].startswith("C:"):      # C10 15 Dec: structural integrity of the GFN2 geometry
        M = j["name"].split(":")[2]; Xa = np.array(j["X"]); s = j["syms"]
        if abs((j.get("cn_now") or 0) - CN0[M]) > 1: return "LABILE" if dft else "VOID"   # ligands lost or solvent piled on
        if j["solvent"] == "SO2" and any(sum(1 for k, b in enumerate(s) if b == "O" and np.linalg.norm(Xa[k] - Xa[i]) < 1.7)
                                         != 2 for i, a in enumerate(s) if a == "S"): return "VOID"   # SO2 scrambled
    flag = j.get("conv") is False or j.get("nimag", 0) > 0
    return j["G"], flag


def GK(sv, L):
    """(S)k and L-(S)k clusters. SO2: GFN2 fused (SO2)2 into an S2O2 ring, so use the DFT re-opts (lowest G of 3 starts)."""
    if sv != "SO2": return G(os.path.join(HERE, "out"), f"K:{sv}:{L}")
    c = []
    for i in range(3):
        n = f"K:{sv}:{L}:s{i}"; g = G(os.path.join(HERE, "out_dft"), n)
        if not isinstance(g, tuple): continue
        j = json.load(open(os.path.join(HERE, "out_dft", n.replace(":", "_") + ".json"))); X = np.array(j["X"]); y = j["syms"]
        if all(sum(1 for k, b in enumerate(y) if b == "O" and np.linalg.norm(X[k] - X[q]) < 1.7) == 2
               for q, a in enumerate(y) if a == "S"): c.append(g)       # every SO2 must still be SO2
    return min(c) if c else None


def out(*a): print(*a, flush=True)
res = {}
# ---- 1. redox switch in NH3
RD = "/home/user/nova/inorganic/readout"
out("## 1. Cu(I)/Cu(II) redox switch in NH3 (240 K)")
out("dG_bind(M,L) = G[M(NH3)n-1 L] + G[NH3] - G[M(NH3)n] - G[L]; ddG_redox = dG_bind(Cu+,L) - dG_bind(Cu2+,L) "
    "= shift of the Cu2+/Cu+ couple: dE = -ddG/F")
out(f"{'letter':10s} {'dG Cu(II)':>10s} {'dG Cu(I)':>9s} {'ddG_redox':>10s} {'dE/V':>7s}  flags")
red = {}
for L in ["acetate", "MeS-", "imidazole", "HS-", "MeNH2", "CN-", "Cl-", "H2O"]:
    g = [G(RD, n) for n in (f"C:Cu2:{L}", "L:NH3", "C:Cu2:NH3", f"L:{L}", f"C:Cu:{L}", "C:Cu:NH3")]
    if None in g: out(f"{L:10s} (pending)"); continue
    if "UNBOUND" in g: out(f"{L:10s} UNBOUND (donor-M > 3.0 A in GFN2 geometry; see cu2fix)"); continue
    d2 = g[0][0] + g[1][0] - g[2][0] - g[3][0]; d1 = g[4][0] + g[1][0] - g[5][0] - g[3][0]
    red[L] = (d2, d1, d1 - d2)
    fl = "".join(c for c, x in zip("abcdef", g) if x[1])
    out(f"{L:10s} {d2:10.1f} {d1:9.1f} {d1-d2:10.1f} {-(d1-d2)/F:7.2f}  {fl}")
if red:
    for i, nm in ((0, "Cu(II)"), (1, "Cu(I)")):
        o = sorted(red, key=lambda l: red[l][i]); out(f"{nm} preference order: " + " > ".join(o))
res["redox"] = red
# ---- 1b. Cu(II) thiolate fix: DFT (M06-2X/SVP+PCM) geometries, M06-2X and TPSSh single points (cu2fix/)
CF = os.path.join(HERE, "cu2fix"); T0 = 240.0; RT0 = R_ * T0
def J(n):
    fn = os.path.join(CF, n.replace(":", "_") + ".json"); return json.load(open(fn)) if os.path.exists(fn) else None
out("\n## 1b. Cu(II)-S letters re-optimised with DFT (Cu-S restrained 2.30 A, then free); 240 K, kJ/mol")
out(f"{'letter':6s} {'Cu-S/A':>6s} {'dG M06':>7s} {'dG TPSSh':>8s}  spin Cu/S (M06)  <S2>  stable  | sink: Cu2+ + L -> Cu+ + 1/2 RSSR + 2 NH3: M06 / TPSSh")
fix = {}
for M2, L, ss in (("Cu2", "MeS-", "MeSSMe"), ("Cu2", "HS-", "HSSH"), ("Fe", "HS-", None)):
    c, p0, n, l, c1, d = J(f"C:{M2}:{L}"), J(f"C:{M2}:NH3"), J("L:NH3"), J(f"L:{L}"), J("C:Cu:NH3") if ss else None, J(f"L:{ss}") if ss else None
    L = L if M2 == "Cu2" else "Fe:" + L
    row = f"{L:6s} "
    if None in (p0, n, l): out(row + "(pending)"); continue
    if c:
        ub = c["donor_M_dist"] > 3.0
        b = {t: c[f"G_{t}"] + n[f"G_{t}"] - p0[f"G_{t}"] - l[f"G_{t}"] for t in ("m06", "tpssh")}
        row += f"{c['donor_M_dist']:6.2f} " + ("UNBOUND".rjust(16) if ub else f"{b['m06']:7.1f} {b['tpssh']:8.1f}")
        row += f"  {c.get('spin_Cu_m06', 0):5.2f}/{c.get('spin_donor_m06', 0):5.2f}     {c.get('S2_m06', 0):5.3f} {str(c.get('stable_internal_m06'))[:5]:>6s}"
        fix[L] = dict(dist=c["donor_M_dist"], dG=None if ub else b)
        if "G_m06_restr" in c:
            br = {t: c[f"G_{t}_restr"] + n[f"G_{t}"] - p0[f"G_{t}"] - l[f"G_{t}"] for t in ("m06", "tpssh")}
            out(row); row = (f"{'  restr':6s} {c['donor_M_dist_restr']:6.2f} {br['m06']:7.1f} {br['tpssh']:8.1f}"
                             f"  {c.get('spin_Cu_m06_restr', 0):5.2f}/{c.get('spin_donor_m06_restr', 0):5.2f}     {c.get('S2_m06_restr', 0):5.3f}"
                             f" {str(c.get('stable_internal_m06_restr'))[:5]:>6s}  (TPSSh spin Cu/S {c.get('spin_Cu_tpssh_restr', 0):.2f}/{c.get('spin_donor_tpssh_restr', 0):.2f})")
            fix[L]["restr"] = dict(dist=c["donor_M_dist_restr"], dG=br)
    else: row += "(complex pending)".rjust(60)
    if c1 and d:
        conv = RT0 * np.log(0.08206 * T0)
        sk = {t: c1[f"G_{t}"] + 0.5 * d[f"G_{t}"] + 2 * (n[f"G_{t}"] + conv + RT0 * np.log(35.0)) - p0[f"G_{t}"]
              - l[f"G_{t}"] - 0.5 * conv for t in ("m06", "tpssh")}
        row += f"  | {sk['m06']:7.1f} / {sk['tpssh']:7.1f}"; fix[L + "_sink"] = sk
    out(row)
res["cu2fix"] = fix
# ---- 2. solvents
D2 = os.path.join(HERE, "out"); dGs = {}
for sv, (eps, T, cS) in SOLV.items():
    RT = R_ * T; corr = RT * np.log(0.08206 * T) + RT * np.log(cS / K)   # (S)k: 1 atm->1 M and [S]/k
    out(f"\n## 2. {sv}  (eps {eps}, {T:.0f} K)   dG(S -> letter), kJ/mol; anions: bare PCM / cluster-continuum (k={K})")
    out(f"{'M':4s} " + " ".join(f"{l:>14s}" for l in LETTERS) + "   best  ddG(2nd)")
    gS = G(D2, f"L:{sv}:{sv}"); gK0 = GK(sv, "-")
    for M in METALS:
        gP = G(D2, f"C:{sv}:{M}:S"); row = []; vals = {}
        for L in LETTERS:
            gC, gL = G(D2, f"C:{sv}:{M}:{L}"), G(D2, f"L:{sv}:{L}")
            if L not in PLAN[sv][1] or M not in PLAN[sv][0]: row.append(f"{'n/a':>14s}"); continue
            if gC in ("UNBOUND", "VOID"): row.append(f"{gC:>14s}"); continue
            if gP == "VOID": row.append(f"{'VOID(parent)':>14s}"); continue
            if None in (gC, gL, gS, gP) or "UNBOUND" in (gL, gS, gP): row.append(f"{'-':>14s}"); continue
            bare = gC[0] + gS[0] - gP[0] - gL[0]; fl = ("*" if (gC[1] or gP[1]) else "") + ("F" if (sv, L) in FORMAL else "")
            cc = None
            if L in ANIONS:
                gK = GK(sv, L)
                if gK and gK0: cc = gC[0] + gS[0] + gK0[0] + corr - gK[0] - gP[0]
            v = cc if cc is not None else bare; vals[L] = v
            row.append(f"{bare:6.1f}/{cc:6.1f}{fl}".rjust(14) if cc is not None else f"{bare:6.1f}{fl}".rjust(14))
        b = ""
        if len(vals) >= 2:
            o = sorted(vals, key=vals.get); b = f"{o[0]:>8s} {vals[o[1]]-vals[o[0]]:6.1f}"
        out(f"{M:4s} " + " ".join(row) + "   " + b)
        for L, v in vals.items():
            if (sv, L) not in FORMAL: dGs[(sv, M, L)] = v      # FORMAL letters are shown, never fed to the reader model
    w = T / 240.0
    out("F = FORMAL (species not present in this solvent; shown for comparison only), * = unconverged/imaginary, n/a = dropped")
    out("VOID = GFN2 geometry broken (metal CN off nominal by >1: ligands lost or solvent piled on; or SO2 scrambled); no dG")
    out(f"window at {T:.0f} K (240 K window scaled by T/240): right letter {-50*w:.0f}..{-21*w:.0f}, ddG >= {18*w:.0f}")
# ---- 2c. C10: DFT re-opt (reopt2.py) of species whose GFN2 geometry was VOID. Each DFT complex is paired with its
# DFT parent (same M06-2X/SVP+PCM geometry route); free S, L and the (S)k / L-(S)k clusters keep GFN2 geometries.
DD = os.path.join(HERE, "out_dft"); dft_rows = {}
out("\n## 2c. DFT re-opt (M06-2X/def2-SVP+PCM geometry, GFN2 RRHO at that geometry, same TZVP+PCM single point)")
out("complex and parent both DFT-optimised; free molecules and H2S clusters from readout2 (GFN2 geometry), SO2 clusters DFT. kJ/mol, bare / cluster-continuum")
for sv, M in (("SO2", "Zn"), ("H2S", "Mg")):
    eps, T, cS = SOLV[sv]; RT = R_ * T; corr = RT * np.log(0.08206 * T) + RT * np.log(cS / K)
    gP, gP0 = G(DD, f"C:{sv}:{M}:S"), G(D2, f"C:{sv}:{M}:S"); gS = G(D2, f"L:{sv}:{sv}"); gK0 = GK(sv, "-")
    if not isinstance(gP, tuple): out(f"{sv:4s} {M:3s} parent: {gP or 'pending'}"); continue
    off = f"{gP[0] - gP0[0]:+.1f}" if isinstance(gP0, tuple) else str(gP0)
    out(f"{sv:4s} {M:3s} parent DFT{' *' if gP[1] else ''}; G(DFT parent) - G(GFN2 parent) = {off} kJ/mol")
    for L in {"SO2": ("acetate", "imidazole", "AcOH"), "H2S": ("HS-", "MeS-")}[sv]:   # the kept set (15 Dec cut)
        gC, gL = G(DD, f"C:{sv}:{M}:{L}"), G(D2, f"L:{sv}:{L}")
        if not isinstance(gC, tuple): out(f"     {L:10s} {gC or 'pending'}"); continue
        bare = gC[0] + gS[0] - gP[0] - gL[0]; cc = None
        if L in ANIONS:
            gK = GK(sv, L)
            if isinstance(gK, tuple) and isinstance(gK0, tuple): cc = gC[0] + gS[0] + gK0[0] + corr - gK[0] - gP[0]
        fl = ("*" if (gC[1] or gP[1]) else "") + ("F" if (sv, L) in FORMAL else "")
        v = cc if cc is not None else bare; dft_rows[f"{sv}|{M}|{L}"] = dict(bare=bare, cc=cc, flag=fl)
        out(f"     {L:10s} {bare:7.1f}" + (f" / {cc:7.1f}" if cc is not None else "") + f" {fl}")
        if (sv, L) not in FORMAL and (sv, M, L) not in dGs: dGs[(sv, M, L)] = v   # fills only GFN2-VOID cells
out("LABILE = DFT also loses the ligand (CN off nominal by >1 or donor-M > 3 A): a real result, not a broken geometry")
out("VOID-untested (dropped 15 Dec, no DFT): SO2 Ca, SO2 Mg, H2S Ca. * = imaginary mode in the GFN2 Hessian at the DFT geometry")
res["dft"] = dft_rows
res["solv"] = {"|".join(k): v for k, v in dGs.items()}
# ---- 3. processive reader per solvent (soft metal reads S letter, hard metal reads O letter)
out("\n## 3. Processive reader per solvent (10 mM letters, k_link 1e-3 /s, 100-letter protein)")
out("k_ex = WATER exchange rates (Helm & Merbach 2005), Arrhenius-scaled; Cu(I) assumed 1e8. Mechanisms change with solvent:")
out("times and errors are shown only as ranges for k_ex x 1e-2 .. x 1e+2; do NOT rank metals by speed. No measured NH3/MeCN anchor used yet.")
proc = {}
for sv, (eps, T, cS) in SOLV.items():
    P.NH3 = cS
    for Ls in (("MeS-", "acetate"), ("MeSH", "AcOH"), ("HS-", "acetate")):
        dG = {(M, L): v for (s, M, L), v in dGs.items() if s == sv}
        for pair in itertools.product(["Cu", "Zn"], ["Mg", "Ca", "Zn"]):
            if pair[0] == pair[1]: continue
            rr = [P.run(pair, dG, T, 1e-3, sh, Ls) for sh in (-2.0, 0.0, 2.0)]
            if None in rr: continue
            e = sorted(r[0] for r in rr); t = sorted(100 * r[1] for r in rr)
            proc[f"{sv}|{pair[0]}/{pair[1]}|{Ls[0]}/{Ls[1]}"] = dict(err=[e[0], e[-1]], t100=[t[0], t[-1]])
            out(f"{sv:6s} {pair[0]}/{pair[1]:3s} {Ls[0]:5s}/{Ls[1]:8s} err/letter {e[0]:8.1e}..{e[-1]:8.1e}  "
                f"time/100-mer {P.fmt_t(t[0])} .. {P.fmt_t(t[-1])}")
res["processive"] = proc
# ---- 4. NH3 carrier-letter set (cellmodels screen round 2): readout discrimination per metal, 240 K
NEWL = ["Me2S", "MeOtBu", "Me2NEt", "cyclopentyl", "Me3N", "Me3P"]; RT240 = R_ * 240.0
out("\n## 4. NH3 carrier letters (240 K): dG(NH3 -> L), kJ/mol; Me3N/Me3P are controls; UNBOUND = donor-M > 3 A (reads as 'none')")
out(f"{'M':4s} " + " ".join(f"{l:>11s}" for l in NEWL) + "   order (4 letters)            min ddG  spread  (RT units)")
new = {}
for M in ["Mg", "Zn", "Cu", "Ca", "Al", "Na"]:
    gP, gN = G(RD, f"C:{M}:NH3"), G(RD, "L:NH3"); row = []; v = {}
    for L in NEWL:
        gC, gL = G(RD, f"C:{M}:{L}"), G(RD, f"L:{L}")
        if gC == "UNBOUND": row.append(f"{'UNBOUND':>11s}"); v[L] = "UNBOUND"; continue
        if None in (gC, gL, gP, gN): row.append(f"{'-':>11s}"); continue
        v[L] = gC[0] + gN[0] - gP[0] - gL[0]; row.append(f"{v[L]:10.1f}" + ("*" if gC[1] else " "))
    four = {l: x for l, x in v.items() if l in NEWL[:4] and x != "UNBOUND"}
    tail = ""
    if len(four) >= 2:
        o = sorted(four, key=four.get); gaps = [four[o[i + 1]] - four[o[i]] for i in range(len(o) - 1)]
        tail = f"{' < '.join(o):30s} {min(gaps):6.1f} {four[o[-1]] - four[o[0]]:7.1f}  ({min(gaps)/RT240:.1f}/{(four[o[-1]]-four[o[0]])/RT240:.1f})"
    out(f"{M:4s} " + " ".join(row) + "   " + tail); new[M] = v
res["carrier_letters"] = new
json.dump(res, open(os.path.join(HERE, os.environ.get("ANALYSIS_JSON", "analysis.json")), "w"), indent=1)   # C10 writes analysis_ws10.json
