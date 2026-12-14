"""Workstream 5 analysis -> tables.md. Usage: python analyze.py"""
import os, json, glob, numpy as np
from common import CALIB, SMD, SOLV_MD, RES, NA
R = 8.314462618
OUT = []
def p(s=""): OUT.append(s)
def ld(pat): return {os.path.basename(f)[:-5]: json.load(open(f)) for f in sorted(glob.glob(os.path.join(RES, pat)))}

# ---------------- 1. calibration of GFN-FF cluster cohesive energies ----------------
coh = ld("coh_*.json")
cal = [(k, coh["coh_" + k]) for k in CALIB if "coh_" + k in coh and coh["coh_" + k]["Ecoh_mean"]]
Ec = np.array([d["Ecoh_mean"] for _, d in cal]); Vv = np.array([d["V_vdw_A3"] for _, d in cal]) * NA / 1e24
dexp = np.array([CALIB[k][1] for k, _ in cal]); Vexp = np.array([CALIB[k][2] for k, _ in cal])
Eexp = dexp ** 2 * Vexp / 1000          # kJ/mol (MPa = J/cm3)
a, b = np.polyfit(Ec, Eexp, 1); kv = (Vexp @ Vv) / (Vv @ Vv)
rmsE = np.sqrt(np.mean((a * Ec + b - Eexp) ** 2)); rmsV = np.sqrt(np.mean((kv * Vv - Vexp) ** 2))
p("## Calibration of cohesive energy (GFN-FF 16-molecule clusters, interaction energy per molecule)")
p(f"E_coh(exp) = {a:.3f} * E_int(GFN-FF) + {b:.2f} kJ/mol, rms {rmsE:.1f} kJ/mol over {len(cal)} liquids; "
  f"V_m = {kv:.3f} * V_vdW, rms {rmsV:.1f} cm3/mol")
p("| liquid | E_int GFN-FF | E_coh exp | E_coh fit | delta exp | delta fit |"); p("|---|---|---|---|---|---|")
for (k, d), e, ee in zip(cal, Ec, Eexp):
    df = np.sqrt((a * e + b) * 1000 / (kv * d["V_vdw_A3"] * NA / 1e24))
    p(f"| {k} | {e:.1f} | {ee:.1f} | {a*e+b:.1f} | {CALIB[k][1]} | {df:.1f} |")

def props(name):
    d = coh.get("coh_" + name.replace(":", "_"))
    if not d or not d["Ecoh_mean"]: return None
    Vm = kv * d["V_vdw_A3"] * NA / 1e24; E = a * d["Ecoh_mean"] + b
    return dict(Vm=Vm, E=E, delta=np.sqrt(max(E, 0) * 1000 / Vm), rho=d["M"] / Vm, M=d["M"])

# ---------------- 2. solvent properties ----------------
import CoolProp.CoolProp as CP
def cp_solv(f, T):
    rho = CP.PropsSI("D", "T", T, "Q", 0, f); M = CP.PropsSI("M", f)
    h = (CP.PropsSI("H", "T", T, "Q", 1, f) - CP.PropsSI("H", "T", T, "Q", 0, f)) * M
    V = M / rho * 1e6; return dict(rho=rho / 1000, V=V, delta=np.sqrt((h - R * T) / V))
SOLV = {"N2 77K": ("Nitrogen", 77), "CH4 111K": ("Methane", 111), "C2H6 184K": ("Ethane", 184),
        "CO2 220K": ("CO2", 220), "CO2 250K": ("CO2", 250), "CO2 280K": ("CO2", 280), "NH3 240K": ("Ammonia", 240)}
S = {k: dict(cp_solv(*v), T=v[1]) for k, v in SOLV.items()}
# liquid S8 at 400 K: rho 1.79, dHvap(S8) ~97 kJ/mol (estimate, +/-10) -> delta ~25.6
S["S8 400K"] = dict(rho=1.79, V=256.5 / 1.79, T=400, delta=np.sqrt((97000 - R * 400) / (256.5 / 1.79)))
p(); p("## Solvents (CoolProp saturated liquid; S8 estimated)")
p("| solvent | T K | rho g/cm3 | V_m cm3/mol | delta MPa^0.5 |"); p("|---|---|---|---|---|")
for k, s in S.items(): p(f"| {k} | {s['T']} | {s['rho']:.3f} | {s['V']:.1f} | {s['delta']:.1f} |")

# ---------------- 3. Hildebrand + calibration on benzene/ethane 94 K ----------------
eth94 = cp_solv("Ethane", 94)
x_obs = 2.37e-7 / (1 / eth94["V"])                     # 2.37e-4 mmol/cm3 (Malaska & Hodyss) -> mole fraction
lna_b = -9870 / R * (1 / 94 - 1 / 278.7)                # benzene solid activity, dHfus 9.87 kJ/mol, Tm 278.7 K
Vb, db = 89.4, 18.8
rs = Vb * 1e-6 * (eth94["delta"] - db) ** 2 * 1e6 / (R * 94)
l12 = (lna_b - rs - np.log(x_obs)) / (2 * Vb * eth94["delta"] * db / (R * 94))
p(); p(f"Calibration: benzene in ethane at 94 K, x_obs = {x_obs:.2e}; ideal x = {np.exp(lna_b):.2e}; "
  f"delta(ethane, 94 K) = {eth94['delta']:.1f}; fitted binary parameter l12 = {l12:.3f} "
  f"(term 2*l12*d1*d2 added to (d1-d2)^2; applied to every solute/solvent pair)")

def lnx(sol, sv, lna=0.0, fh=False):
    s = S[sv]; T = s["T"]; chi_v = ((s["delta"] - sol["delta"]) ** 2 + 2 * l12 * s["delta"] * sol["delta"]) / (R * T)
    if not fh: return lna - sol["Vm"] * chi_v
    # Flory-Huggins for the solute (r = V2/V1), dilute: ln phi2 = ln a2 + (r-1) - r*chi, chi = V1*chi_v
    r = sol["Vm"] / s["V"]; lnphi = lna + (r - 1) - r * s["V"] * chi_v
    return lnphi + np.log(s["V"] / sol["Vm"])     # phi -> mole fraction (dilute)

SOLS = [k for k in coh if not k[4:] in CALIB]
p(); p("## Estimated mole-fraction solubility, log10 x (regular solution + l12; amorphous solute a=1 / "
       "crystalline a from Walden rule with Tm=350 K)")
p("| solute | M | V_m | delta | rho g/cm3 | " + " | ".join(S) + " |"); p("|---" * (5 + len(S)) + "|")
tab = {}
for k in SOLS:
    name = k[4:]; pr = props(name)
    if not pr: continue
    cells = []
    for sv, s in S.items():
        lnac = min(0.0, -56.5 / R * (350 - s["T"]) / s["T"] * 1)
        x1, x2 = lnx(pr, sv) / np.log(10), lnx(pr, sv, lnac) / np.log(10)
        tab[(name, sv)] = (x1, x2, lnx(pr, sv, 0.0, True) / np.log(10))
        cells.append(f"{max(x1, -99):.1f} / {max(x2, -99):.1f}")
    p(f"| {name} | {pr['M']:.0f} | {pr['Vm']:.0f} | {pr['delta']:.1f} | {pr['rho']:.2f} | " + " | ".join(cells) + " |")
p(); p("Flory-Huggins variant (amorphous solute), log10 x:")
p("| solute | " + " | ".join(S) + " |"); p("|---" * (1 + len(S)) + "|")
for k in SOLS:
    name = k[4:]
    if (name, "NH3 240K") in tab: p(f"| {name} | " + " | ".join(f"{max(tab[(name, sv)][2], -99):.1f}" for sv in S) + " |")

# ---------------- 4. SMD ----------------
smd = ld("smd_*.json")
if smd:
    p(); p("## SMD (B3LYP/def2-SVP, GFN2 gas geometry) solvation free energy gas->solvent, kJ/mol (1 M -> 1 M)")
    sv = list(SMD); p("| solute | " + " | ".join(sv) + " | dG(NH3->CH4) | dG(NH3->N2) |"); p("|---" * (3 + len(sv)) + "|")
    for k, d in smd.items():
        g = d["dG_smd_kJ"]; f = lambda x: "-" if x is None else f"{x:.1f}"
        tr = lambda a_: None if g.get(a_) is None or g.get("NH3_240K") is None else g[a_] - g["NH3_240K"]
        p(f"| {k[4:]} | " + " | ".join(f(g.get(s)) for s in sv) + f" | {f(tr('CH4_111K'))} | {f(tr('N2_77K'))} |")

# ---------------- 5. MD ----------------
md = ld("md_*.json")
if md:
    p(); p("## Explicit-solvent GFN-FF MD (8-mer, 400 ps, droplet in a soft spherical wall; stats over last 300 ps)")
    p("| backbone | seq | solvent | T | seeds | Rg A (sd) | Rg start->end | nonlocal contacts | solvent CN/heavy atom "
      "| frac heavy atoms w/o solvent | COM offset/R | max bond A |"); p("|---" * 12 + "|")
    grp = {}
    for d in md.values(): grp.setdefault((d["fam"], d["seq"], d["solv"]), []).append(d)
    for (f, q, s), L in sorted(grp.items(), key=lambda x: (x[0][2], x[0][0], x[0][1])):
        m_ = lambda key: np.mean([d[key] for d in L])
        p(f"| {f} | {q} | {s} | {L[0]['T']} | {len(L)} | {m_('Rg_mean'):.1f} ({m_('Rg_sd'):.1f}) | "
          f"{'; '.join(f'{d['Rg_first']:.1f}->{d['Rg_last']:.1f}' for d in L)} | {m_('nonlocal_contacts_mean'):.1f} | "
          f"{m_('solvent_CN_per_heavy'):.1f} | {m_('frac_heavy_no_solvent'):.2f} | {m_('com_offset_over_R'):.2f} | "
          f"{max(d['max_bond_len'] for d in L):.2f} |")

# ---------------- 6. reactive GFN2 MD ----------------
rx = ld("rx_*.json")
if rx:
    p(); p("## GFN2-xTB reactive MD (4-mer apbs, ~150 solvent atoms, 10 ps, 1 fs, no SHAKE)")
    p("| backbone | solvent | T | ps | heavy-atom bonds broken | heavy-atom bonds formed | X-H changes (broken/formed) |")
    p("|---|---|---|---|---|---|---|")
    for d in rx.values():
        p(f"| {d['fam']} | {d['solv']} | {d['T']} | {d['ps']:.1f} | {', '.join(d['broken_heavy']) or '-'} | "
          f"{', '.join(d['formed_heavy']) or '-'} | {len(d['broken']) - len(d['broken_heavy'])}/"
          f"{len(d['formed']) - len(d['formed_heavy'])} |")

# ---------------- 7. density / Peclet ----------------
p(); p("## Density (Bains criterion) and sedimentation Peclet number for a 1 um cell (r = 0.5 um)")
p("Pe = (4pi/3) * drho * g * r^4 / kT (viscosity cancels); cell = 30 vol% nova 4-mer polymer in the solvent.")
rp = [props("tet:" + f) for f in ["phosphoramidate", "aminoborane", "phosphazene", "thiazyl_phos", "mixPA_BN_one"]]
rp = [x["rho"] for x in rp if x]
if rp:
    rho_p = float(np.mean(rp)); p(f"Polymer density from calibrated V_m of the 4-mers: {', '.join(f'{x:.2f}' for x in rp)} "
                                  f"g/cm3 (mean {rho_p:.2f})")
    p("| solvent | rho solvent | rho polymer / rho solvent | Pe Earth (g 9.81) | Pe Titan (g 1.35) |"); p("|---|---|---|---|---|")
    extra = {"LiKNO3 420K": dict(rho=1.90, T=420)}
    for k, s in {**S, **extra}.items():
        dr = 0.3 * (rho_p - s["rho"]) * 1000; r = 0.5e-6
        pe = lambda g: 4 * np.pi / 3 * dr * g * r ** 4 / (1.380649e-23 * s["T"])
        p(f"| {k} | {s['rho']:.2f} | {rho_p / s['rho']:.2f} | {pe(9.81):.2f} | {pe(1.352):.2f} |")
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "tables.md"), "w").write("\n".join(OUT) + "\n")
print("\n".join(OUT[:30]))
