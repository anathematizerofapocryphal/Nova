"""Workstream 5 analysis -> tables.md. Usage: python analyze.py"""
import os, json, glob, numpy as np
from common import CALIB, POLY, APOLAR, SMD, SOLV_MD, RES, NA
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

# Extrapolation to big solutes: the linear fit was made at E_coh 25-51 kJ/mol; 4-mers sit at E_int 135-295, so its
# intercept matters. Alternative: proportional fit through the origin. The polymer 4-mers (known delta) pick one.
kp = (Ec @ Eexp) / (Ec @ Ec)
rmsP = np.sqrt(np.mean((kp * Ec - Eexp) ** 2))
p(f"Proportional alternative: E_coh(exp) = {kp:.3f} * E_int, rms {rmsP:.1f} kJ/mol on the same liquids.")
MODELS = {"linear": lambda e: a * e + b, "proportional": lambda e: kp * e}

def delta_of(d, model):
    Vm = kv * d["V_vdw_A3"] * NA / 1e24; return np.sqrt(max(MODELS[model](d["Ecoh_mean"]), 0) * 1000 / Vm)

poly = [(k, coh["coh_poly_" + k]) for k in POLY if coh.get("coh_poly_" + k, {}).get("Ecoh_mean")]
MODEL = "linear"
p(); p("## Check on polymers with known delta (methyl-capped 4-mers, same cluster protocol)")
if poly:
    p("| polymer | E_int | delta linear | delta proportional | delta exp (range) |"); p("|---|---|---|---|---|")
    err = {m: [] for m in MODELS}
    for k, d in poly:
        dl, dp = delta_of(d, "linear"), delta_of(d, "proportional"); de, (r0, r1) = POLY[k][1], POLY[k][2]
        err["linear"].append(dl - de); err["proportional"].append(dp - de)
        p(f"| {k} | {d['Ecoh_mean']:.0f} | {dl:.1f} | {dp:.1f} | {de} ({r0}-{r1}) |")
    rms = {m: float(np.sqrt(np.mean(np.square(v)))) for m, v in err.items()}
    MODEL = min(rms, key=rms.get)
    p(f"rms error: linear {rms['linear']:.1f}, proportional {rms['proportional']:.1f} MPa^0.5 -> using **{MODEL}**"
      f" ({len(poly)} of {len(POLY)} polymers done).")
else:
    p("Polymer clusters not finished yet: the table below uses the linear fit and is provisional.")

def props(name):
    d = coh.get("coh_" + name.replace(":", "_"))
    if not d or not d["Ecoh_mean"]: return None
    Vm = kv * d["V_vdw_A3"] * NA / 1e24; E = MODELS[MODEL](d["Ecoh_mean"])
    return dict(Vm=Vm, E=E, delta=np.sqrt(max(E, 0) * 1000 / Vm), rho=d["M"] / Vm, M=d["M"],
                delta_lin=delta_of(d, "linear"), delta_prop=delta_of(d, "proportional"))

# ---------------- 2. solvent properties ----------------
import CoolProp.CoolProp as CP
def cp_solv(f, T):
    rho = CP.PropsSI("D", "T", T, "Q", 0, f); M = CP.PropsSI("M", f)
    h = (CP.PropsSI("H", "T", T, "Q", 1, f) - CP.PropsSI("H", "T", T, "Q", 0, f)) * M
    V = M / rho * 1e6; return dict(rho=rho / 1000, V=V, delta=np.sqrt((h - R * T) / V))
SOLV = {"N2 77K": ("Nitrogen", 77), "CH4 94K": ("Methane", 94), "CH4 111K": ("Methane", 111), "C2H6 94K": ("Ethane", 94), "C2H6 184K": ("Ethane", 184),
        "CO2 220K": ("CO2", 220), "CO2 250K": ("CO2", 250), "CO2 280K": ("CO2", 280), "NH3 240K": ("Ammonia", 240)}
S = {k: dict(cp_solv(*v), T=v[1]) for k, v in SOLV.items()}
# liquid S8 at 400 K: rho 1.79, dHvap(S8) ~97 kJ/mol (estimate, +/-10) -> delta ~25.6
S["S8 400K"] = dict(rho=1.79, V=256.5 / 1.79, T=400, delta=np.sqrt((97000 - R * 400) / (256.5 / 1.79)))
p(); p("## Solvents (CoolProp saturated liquid; S8 estimated)")
p("| solvent | T K | rho g/cm3 | V_m cm3/mol | delta MPa^0.5 |"); p("|---|---|---|---|---|")
for k, s in S.items(): p(f"| {k} | {s['T']} | {s['rho']:.3f} | {s['V']:.1f} | {s['delta']:.1f} |")

# ---------------- 3. Hildebrand + calibration on benzene/ethane 94 K ----------------
# per-solvent calibration: one measured solid solubility per cryogen -> binary parameter l12 (term 2*l12*d1*d2
# added to (d1-d2)^2). Solid activity from dHfus/Tm; subcooled-liquid solute delta and V from data.
co2 = cp_solv("CO2", 217)                                   # subcooled-liquid CO2 at its triple point
CALPTS = {  # solvent: (solute, T, x_obs, dHfus, Tm, V2, delta2, source)
    "N2 77K": ("CO2(s)", 77.0, 3.25e-6, 9020, 216.6, co2["V"], co2["delta"], "Southampton (eprints 461197), T assumed 77 K"),
    "CH4 111K": ("CO2(s)", 111.7, 1.08e-4, 9020, 216.6, co2["V"], co2["delta"], "Southampton binary value, T assumed 111.7 K"),
    "C2H6 184K": ("benzene(s)", 94.0, 2.37e-7 * cp_solv("Ethane", 94)["V"], 9870, 278.7, 89.4, 18.8,
                  "Malaska & Hodyss (JPL), 2.37e-4 mmol/cm3 at 94 K")}
L12 = {}
p(); p("## Per-solvent calibration (Hildebrand regular solution + binary parameter l12)")
p("| solvent | calibrant | T K | x obs | x ideal | delta1 at T | delta2 | l12 | source |"); p("|---|---|---|---|---|---|---|---|---|")
fl = {"N2 77K": "Nitrogen", "CH4 111K": "Methane", "C2H6 184K": "Ethane"}
for sv, (sol, T, xo, dh, tm, V2, d2, src) in CALPTS.items():
    d1 = cp_solv(fl[sv], T)["delta"]; lna = -dh / R * (1 / T - 1 / tm)
    l = (lna - V2 * (d1 - d2) ** 2 / (R * T) - np.log(xo)) / (2 * V2 * d1 * d2 / (R * T)); L12[sv] = l
    p(f"| {sv} | {sol} | {T} | {xo:.2e} | {np.exp(lna):.2e} | {d1:.1f} | {d2:.1f} | {l:.3f} | {src} |")
lo, hi = 0.0, 0.16
# l12 actually applied (15 Dec revision, coordinator's re-fit with measured data, nova/cellmodels/RESULTS.md):
# aromatics in C2H6 at 94 K give l12 0.037/-0.011/0.023 (mean ~0.02); CO2(s) gives ~0.16 in CH4 and C2H6, so the
# CO2 point overstates l12 for hydrocarbon-like solutes by ~0.15. l12 is a pair property: alkyl solutes in liquid
# CO2 take the CO2-alkane value ~0.16. N2 and S8 stay unpinned.
L12USE = {"N2 77K": (0.02, 0.16, "unpinned (CO2 point not representative; N2-alkane poorly miscible)"),
          "CH4 111K": (0.0, 0.04, "pinned ~0.02 (alkyl/aromatic data)"), "CH4 94K": (0.0, 0.04, "pinned ~0.02"), "C2H6 94K": (-0.01, 0.04, "pinned ~0.02"),
          "C2H6 184K": (-0.01, 0.04, "pinned ~0.02 (94 K data)"), "CO2 220K": (0.156, 0.172, "pinned ~0.16 (CO2-hydrocarbon)"),
          "CO2 250K": (0.156, 0.172, "pinned ~0.16"), "CO2 280K": (0.156, 0.172, "pinned ~0.16"),
          "NH3 240K": (0.0, 0.0, "l12 = 0, H-bonding not captured"), "S8 400K": (lo, hi, "unpinned")}
p("Applied l12 range per solvent (the CO2-based CH4 value above is not used for hydrocarbon-like solutes):")
for k, (l0, l1, why) in L12USE.items(): p(f"- {k}: {l0:.3f} to {l1:.3f}, {why}")
p("Molten salt: regular-solution theory does not apply (ionic melt); see MD.")

def lnx(sol, sv, lna=0.0, fh=False, l12=None):
    s = S[sv]; T = s["T"]; l12 = np.mean(L12USE[sv][:2]) if l12 is None else l12
    chi_v = ((s["delta"] - sol["delta"]) ** 2 + 2 * l12 * s["delta"] * sol["delta"]) / (R * T)
    if not fh: return lna - sol["Vm"] * chi_v
    r = sol["Vm"] / s["V"]; lnphi = lna + (r - 1) - r * s["V"] * chi_v   # Flory-Huggins, dilute solute
    return lnphi + np.log(s["V"] / sol["Vm"])

ST = [k for k in S if not k.startswith("NH3")]   # regular solution can't handle H-bonding: no NH3 column (review item 11)
SOLS = [k for k in coh if not k[4:] in CALIB and not k.startswith(("coh_poly_", "coh_apo_"))]
p(); p("## Estimated mole-fraction solubility, log10 x (regular solution + per-solvent l12; amorphous solute a=1 / "
       "crystalline a from Walden rule with Tm=350 K; l12 range per solvent as listed above)")
p("The crystalline numbers are ILLUSTRATIVE only: Tm = 350 K is assumed for every solute, not measured. "
  "NH3 is left out: regular-solution theory cannot handle H-bonding.")
p(f"Each cell: x at the high..low l12 of that solvent, amorphous / crystalline. delta from the {MODEL} fit; "
  "delta_lin / delta_prop give both extrapolations.")
p("| solute | M | V_m | delta | delta_lin / delta_prop | rho g/cm3 | " + " | ".join(ST) + " |"); p("|---" * (6 + len(ST)) + "|")
tab = {}
for k in SOLS:
    name = k[4:]; pr = props(name)
    if not pr: continue
    cells = []
    for sv in ST:
        s = S[sv]; lnac = min(0.0, -56.5 / R * (350 - s["T"]) / s["T"] * 1)
        x1, x2 = lnx(pr, sv) / np.log(10), lnx(pr, sv, lnac) / np.log(10)
        tab[(name, sv)] = (x1, x2, lnx(pr, sv, 0.0, True) / np.log(10))
        xp = lnx(pr, sv, 0.0, l12=L12USE[sv][1]) / np.log(10); xo = lnx(pr, sv, 0.0, l12=L12USE[sv][0]) / np.log(10)
        dc = (x2 - x1)
        cells.append(f"{max(xp, -99):.1f}..{max(xo, -99):.1f} / {max(xp + dc, -99):.1f}..{max(xo + dc, -99):.1f}")
    p(f"| {name} | {pr['M']:.0f} | {pr['Vm']:.0f} | {pr['delta']:.1f} | {pr['delta_lin']:.1f} / {pr['delta_prop']:.1f} | "
      f"{pr['rho']:.2f} | " + " | ".join(cells) + " |")
p(); p("Flory-Huggins variant (amorphous solute), log10 x:")
p("| solute | " + " | ".join(ST) + " |"); p("|---" * (1 + len(ST)) + "|")
for k in SOLS:
    name = k[4:]
    if (name, ST[0]) in tab: p(f"| {name} | " + " | ".join(f"{max(tab[(name, sv)][2], -99):.1f}" for sv in ST) + " |")

# ---------------- 3b. apolar backbones for a cold-liquid cell ----------------
apo = [(k, coh["coh_apo_" + k]) for k in APOLAR if coh.get("coh_apo_" + k, {}).get("Ecoh_mean")]
if apo:
    bias = np.mean([POLY[k][1] - delta_of(d, "proportional") for k, d in poly if k in ("PE", "PDMS")]) if poly else 0.0
    CS = {"CH4 111K": (0.02, 0.02), "CH4 94K": (0.02, 0.02), "C2H6 94K": (0.02, 0.02), "C2H6 184K": (0.02, 0.02),
          "N2 77K": (0.02, 0.10), "CO2 250K": (0.16, 0.16)}
    chi = lambda dd, sv, l: S[sv]["V"] * ((S[sv]["delta"] - dd) ** 2 + 2 * l * S[sv]["delta"] * dd) / (R * S[sv]["T"])
    p(); p("## Apolar backbones (methyl-capped 4-mers, residues R = CH2SMe, CH2CN, 2-furyl, isobutyl)")
    p(f"delta from the proportional fit plus the apolar-polymer bias {bias:+.1f} MPa^0.5 (mean of PE and PDMS; the "
      "polar polymers read 1.4-4.8 low, so a polar link would be underestimated). Flory-Huggins chi = V1[(d1-d2)^2 + "
      "2 l12 d1 d2]/RT with l12 0.02 (CH4, C2H6), 0.16 (CO2), 0.02-0.10 (N2); no entropic 0.34 term. Pass: chi < 0.5 "
      "(**bold**). Uncertainty on delta is about +-1.5, i.e. chi +-0.3 to 0.6 in these solvents.")
    p("| backbone | E_int | delta | " + " | ".join(CS) + " |"); p("|---" * (3 + len(CS)) + "|")
    for k, d in apo:
        dd = delta_of(d, "proportional") + bias; cells = []
        for sv, (l0, l1) in CS.items():
            c0, c1 = chi(dd, sv, l0), chi(dd, sv, l1)
            t = f"{c0:.2f}" if l0 == l1 else f"{c0:.2f}-{c1:.2f}"
            cells.append(f"**{t}**" if c1 < 0.5 else t)
        p(f"| {k} | {d['Ecoh_mean']:.0f} | {dd:.1f} | " + " | ".join(cells) + " |")

# ---------------- 4. SMD ----------------
smd = ld("smd_*.json")
if smd:
    p(); p("## SMD (B3LYP/def2-SVP, GFN2 gas geometry) solvation free energy gas->solvent, kJ/mol (1 M -> 1 M)")
    p("N2 (77 K), CH4 (111 K) and S8 columns are QUALITATIVE: the SMD non-electrostatic (CDS) terms were fitted at "
      "298 K, so at 77-111 K they are extrapolated by about 200 K, and S8 (n 1.87, surface tension 86 mN/m) lies outside "
      "the SMD training set.")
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
    p("10 ps at these temperatures only samples barriers below about 60-70 kJ/mol. An empty row means "
      "'no fast reaction', not 'stable'.")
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
