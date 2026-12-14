"""H-bond code fidelity per solvent from Hunter's solvent-competition model.

Per donor-acceptor contact:  dG_c = -(alpha - alpha_S)(beta - beta_S)   kJ/mol
(Hunter, Angew. Chem. 2004).  A contact helps recognition only if it is more
favourable than the solvent-solvent and solute-solvent contacts it replaces.

Calibration.  The MEP->alpha/beta formulas were fitted to AM1 surfaces; at
B3LYP/6-31G* the alpha values come out close (water 2.98 vs 2.8, chloroform
2.23 vs 2.2) but beta comes out too large (water 6.87 vs 4.5).  beta is
therefore rescaled linearly through two anchors whose Hunter values are well
established: water 4.5 and chloroform 0.8 (an approximate fit; DMSO 8.9 is
used as an out-of-sample check).

Code models (three contacts per letter pair, as in G.C):
  binary   (DDA/AAD-type): wrong partner keeps 0 contacts -> ddG = 3 c
  quaternary {DDD,DAA,ADA,AAD} vs complements: closest wrong partner keeps
           1 contact                                         -> ddG = 2 c
  per-letter error ~ exp(-ddG/RT)  (equilibrium limit)
For each solvent the best donor and acceptor that SURVIVE there are used.
"""
import json, math, os

HERE = os.path.dirname(os.path.abspath(__file__))
R = 8.314462618e-3

mep = json.load(open(os.path.join(HERE, "mep.json")))

# Calibration (revised).  Raw MEP alpha/beta already match literature anchors
# (DMSO 8.1 vs 8.9, acetone 5.7 vs 5.8, methanol 5.9 vs 5.8, Me3PO 10.2 vs 10.7,
# N-methylacetamide 7.9 vs 8.3, phenol alpha 3.8 vs 3.8).  Outliers: liquid
# water (network lowers beta: 6.9 -> 4.5), amines (5.4 vs 7.1, x1.3) and
# nitriles (6.9 vs 4.7, x0.68).  So: raw values + literature solvent values
# where known [S~] + those two class corrections.
LIT = {"water": (2.8, 4.5), "chloroform": (2.2, 0.8), "methanol": (2.7, 5.8),
       "benzene": (1.0, 2.0), "toluene": (1.0, 2.2), "acetonitrile": (1.7, 4.7)}
AMINE = {"trimethylamine", "methylamine", "ammonia", "hydrazine", "ethylenediamine"}
NITRILE = {"HCN", "acetonitrile"}
# Liquid NH3 has no published Kamlet-Taft beta.  Amine solvents sit at KT beta
# 0.62-0.72 (stenutz.eu/chem/solv26.php); KT->Hunter factor from water
# (0.47->4.5) and methanol (0.66->5.8) is about 9.2, so beta_S(NH3) ~ 6.5 [inferred].
NH3_BETA = 6.5


def alpha(name):
    return LIT[name][0] if name in LIT else mep[name]["alpha"]


def beta(name):
    if name == "ammonia" and NH3_BETA is not None:
        return NH3_BETA
    if name in LIT:
        return LIT[name][1]
    b = mep[name]["beta"]
    if name in AMINE: b *= 1.3
    if name in NITRILE: b *= 0.68
    return b


# solvents: (MEP entry, T, donors that survive, acceptors that survive)
#   survival rules (reasons):
#   - strong bases (amines, amidines, guanidines, N-oxides) are protonated in HF/H2SO4 (H0 -11 to -15)
#   - acidic donors (phenol, carboxylic acid, cyanuric acid, sulfonamide NH) are deprotonated in NH3/en/N2H4
#   - amines react with SO2 (R3N.SO2 adducts) and CO2 (carbamates); used only where noted
ALLD = ["N-methylacetamide", "phenol", "acetic acid", "N-methylmethanesulfonamide", "methylurea",
        "cyanuric acid", "uracil", "imidazole", "aniline", "2-aminopyridine", "melamine", "trimethylsilanol"]
ALLA = ["trimethylphosphine oxide", "trimethylamine N-oxide", "N-methylacetamide", "pyridine",
        "dimethyl sulfoxide", "trimethylamine", "acetamidine", "imidazole", "acetone", "melamine",
        "dimethylphosphinic amide"]
NEUTRAL_D = ["N-methylacetamide", "methylurea", "imidazole", "aniline", "2-aminopyridine", "melamine",
             "trimethylsilanol"]
WEAKBASE_A = ["N-methylacetamide", "dimethyl sulfoxide", "acetone", "trimethylphosphine oxide",
              "dimethylphosphinic amide"]
SOLV = {
    "water":        ("water", 298, ALLD, ALLA),
    "liquid NH3":   ("ammonia", 240, NEUTRAL_D, ALLA),
    "ethylenediamine": ("ethylenediamine", 298, NEUTRAL_D, ALLA),
    "hydrazine":    ("hydrazine", 298, NEUTRAL_D, ALLA),
    "formamide":    ("formamide", 298, ALLD, ALLA),
    "HCN":          ("HCN", 280, ALLD, ALLA),
    "methanol":     ("methanol", 298, ALLD, ALLA),
    "HF":           ("HF", 273, ALLD, []),            # P2: every basic site protonated
    "H2SO4":        ("sulfuric acid", 330, ALLD, []),
    "H2S":          ("H2S", 200, ALLD, ALLA),
    "SO2":          ("SO2", 250, ALLD, WEAKBASE_A),
    "liquid CO2":   ("CO2", 260, ALLD, WEAKBASE_A + ["pyridine"]),
    "toluene":      ("toluene", 298, ALLD, ALLA),
    "benzene":      ("benzene", 298, ALLD, ALLA),
    "chloroform":   ("chloroform", 298, ALLD, ALLA),
    "liquid sulfur (S8)": ("S8", 400, ["N-methylacetamide", "phenol", "methylurea", "cyanuric acid", "uracil"],
                           WEAKBASE_A),               # amines open S8 rings
    "ethane (Titan)": ("ethane", 94, ALLD, ALLA),
    "methane (Titan)": ("methane", 94, ALLD, ALLA),
    "liquid N2":    ("N2", 77, ALLD, ALLA),
    "CS2":          ("CS2", 298, ALLD, ALLA),
}


def contact(d, a, sv):
    return -(alpha(d) - alpha(sv)) * (beta(a) - beta(sv))


def best(sname):
    sv, T, D, A = SOLV[sname]
    if not D or not A:
        return None
    cands = [(contact(d, a, sv), d, a) for d in D for a in A if d in mep and a in mep]
    c, d, a = min(cands)
    return c, d, a


if __name__ == "__main__":
    print(f"{'solvent':20s} {'aS':>5s} {'bS':>5s} {'c/kJ':>6s} {'bin err':>9s} {'quat err':>9s}  best pair")
    out = {}
    for s, (sv, T, D, A) in SOLV.items():
        b = best(s)
        aS, bS = alpha(sv), beta(sv)
        if b is None:
            print(f"{s:20s} {aS:5.2f} {bS:5.2f}   none: no surviving acceptor (protonated)")
            out[s] = dict(alphaS=aS, betaS=bS, contact=None)
            continue
        c, d, a = b
        e2 = math.exp(-3 * (-c) / (R * T)) if c < 0 else 1.0
        e4 = math.exp(-2 * (-c) / (R * T)) if c < 0 else 1.0
        print(f"{s:20s} {aS:5.2f} {bS:5.2f} {c:6.1f} {e2:9.1e} {e4:9.1e}  {d} . {a}")
        out[s] = dict(alphaS=aS, betaS=bS, contact=c, err_binary=e2, err_quaternary=e4, donor=d, acceptor=a, T=T)
    json.dump(out, open(os.path.join(HERE, "hbond.json"), "w"), indent=1)
    # sensitivity: bulk liquid NH3 may be self-associated like water (beta lowered)
    for nb in (5.5, 6.5, 7.5, 9.4 * 1.3):
        NH3_BETA = nb
        c, d, a = best("liquid NH3")
        print(f"NH3 with beta_S = {nb:4.1f}: c = {c:5.1f} kJ/mol, binary err {math.exp(3*c/(R*240)):.1e}, quaternary {math.exp(2*c/(R*240)):.1e}")
