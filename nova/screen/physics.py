"""Solvent-physics screen (no quantum chemistry): kinetic window, charge-code
window, solvophobic drive.  Property values are approximate literature values
from memory [S~]; each is an order-of-magnitude input, flagged in the output.

Kinetic window (Eyring): copy step barrier upper bound (absolute) and the
backbone-minus-copy barrier gap needed (relative); see kinetic_window().
Charge code (primitive ions, contact r = 5 A):
  U = 1389.35/(eps_r * r) kJ/mol ; per-letter error ~ exp(-2U/RT)
  Bjerrum length lB = 1389.35/(eps_r*RT) A ; counter-ions stay bound if lB/r > 4
Solvophobic drive: Gordon parameter G = gamma / Vm^(1/3)  (J/m^3);
  amphiphile self-assembly in practice needs G >~ 1.3 (water 2.74).
"""
import math, json

R = 8.314462618e-3   # kJ/mol/K
KB_H = 2.083661912e10  # k_B/h, 1/(s K)

# name: (T_K, eps_r, gamma_mN_per_m, Vm_cm3_per_mol, liquid range note, planetary note)
SOLV = {
    "water":            (298, 78.4, 72.0, 18.1, "273-373 K @1 bar", "common"),
    "liquid NH3":       (240, 22.4, 33.0, 25.0, "195-240 K @1 bar; to 405 K under pressure", "common beyond snow line"),
    "ethylenediamine":  (298, 12.9, 41.0, 66.8, "284-390 K", "no known abiotic source in bulk"),
    "hydrazine":        (298, 51.7, 66.4, 31.4, "275-387 K", "rare; photochemical traces only"),
    "formamide":        (298, 109., 58.2, 39.9, "276-483 K", "local: HCN + water, evaporative pools"),
    "HCN":              (280, 115., 18.3, 39.6, "260-299 K", "rare as bulk liquid"),
    "methanol":         (298, 32.7, 22.1, 40.6, "176-338 K", "rare as bulk liquid"),
    "HF":               (273, 84.0, 10.1, 20.0, "190-293 K", "F about 1e-4 of O: no bulk liquid expected"),
    "H2SO4 (98%)":      (330, 100., 55.0, 53.6, "283-610 K", "Venus-type cloud droplets"),
    "H2S":              (200, 9.3, 29.0, 35.8, "188-213 K", "volcanic, cold worlds; minor"),
    "SO2":              (250, 15.0, 27.0, 43.8, "198-263 K", "Io-type volcanic worlds"),
    "liquid CO2":       (260, 1.6, 9.0, 40.0, "217-304 K, >5.2 bar", "thick-CO2 super-Earths, subsurface"),
    "scCO2 (cool)":     (330, 1.5, 0.0, 60.0, ">304 K, >74 bar", "massive CO2 atmospheres"),
    "toluene/aromatic oil": (298, 2.4, 28.4, 106.3, "178-384 K", "carbon-rich (C/O>0.8) worlds"),
    "alkane oil (hexane)": (298, 1.9, 18.0, 131., "178-342 K (heavier alkanes wider)", "carbon-rich worlds"),
    "ethane (Titan)":   (94, 1.9, 32.0, 46.0, "90-185 K", "Titan lakes"),
    "methane (Titan)":  (94, 1.7, 17.0, 36.0, "91-112 K", "Titan lakes"),
    "liquid N2":        (77, 1.43, 8.9, 34.7, "63-126 K (pressure)", "Pluto/Triton past"),
    "liquid H2":        (20, 1.23, 2.0, 28.4, "14-33 K", "none known"),
    "liquid sulfur":    (400, 3.5, 60.0, 142., "388-718 K", "Io flows"),
    "chloroaluminate melt": (450, 10.0, 90.0, 70.0, "~380-600 K (AlCl3-NaCl)", "speculative: HCl-rich volcanic"),
    "fluoride melt (FLiBe)": (750, 10.0, 200., 16.0, "640-1000 K", "speculative"),
    "carbonate melt":   (800, 10.0, 150., 40.0, "~770-900 K (natrocarbonatite)", "Earth: Ol Doinyo Lengai"),
    "silicate melt":    (1400, 10.0, 350., 25.0, ">1300 K", "magma oceans"),
    "liquid metal (Ga/Fe)": (1000, 1e9, 700., 10.0, "varies", "cores"),
}


YEAR = 3.156e7
# Kinetic rule (revised after user correction; the earlier absolute
# "backbone bond >= 1e8 yr" rule was wrong -- DNA itself fails it: a single
# depurination site lasts ~1e2-1e3 yr at 37 C [S~], yet cells persist because
# damage per genome per generation stays below ~1 and is repaired).
#
#  (1) Absolute, only an UPPER bound on copying: doubling time <= 1e4 yr
#      (~100 doublings inside a 1e6-yr climate epoch); n_s sequential
#      uncatalysed steps per doubling  ->  t_step <= 1e4 yr / n_s.
#  (2) Relative, backbone vs copying: damage per genome per generation
#      N * t_gen / tau_bond <= r  (r = repair/redundancy factor; r = 1 no repair)
#      -> tau_bond / t_step >= N * n_s / r
#      -> dG_backbone - dG_copy >= RT ln(N * n_s / r)
#  There is no absolute lower bound on backbone stability: a fast copier can
#  live with a fragile backbone.
N_LETTERS = 1e3
N_STEPS = 1e3


def kinetic_window(T, n_steps=N_STEPS, n_letters=N_LETTERS):
    rate0 = KB_H * T
    t_step = 1e4 * YEAR / n_steps
    copy_max = R * T * math.log(rate0 * t_step)
    gap_norepair = R * T * math.log(n_letters * n_steps)
    gap_repair = R * T * math.log(n_letters * n_steps / 1e3)
    return copy_max, gap_norepair, gap_repair


def concentration_penalty(T, c_solvent=40.0, c_monomer=1e-6):
    """Copying is bimolecular in monomer; damage is pseudo-first-order in
    solvent.  Without a concentration mechanism the gap must also cover
    RT ln(c_solvent / c_monomer) (reviewer finding; ~35-44 kJ/mol)."""
    return R * T * math.log(c_solvent / c_monomer)


def manning_net_fraction(T, eps, spacing_A=6.0):
    """Fraction of nominal charge left on a polyion after counter-ion
    condensation (Manning): 1/xi for xi = lB/b > 1."""
    lB = 1389.35 / (eps * R * T)
    xi = lB / spacing_A
    return 1.0 if xi <= 1 else 1.0 / xi


def dna_check():
    """E. coli: genome 4.6e6 bp, 20 min generation, depurination ~730 yr/site."""
    return 4.6e6 * (20 * 60) / (730 * YEAR)


if __name__ == "__main__" and False:
    pass


def charge_code(T, eps, r=5.0):
    if eps > 1e6:
        return None
    U = 1389.35 / (eps * r)
    err = math.exp(-2 * U / (R * T))
    lB = 1389.35 / (eps * R * T)
    return U, err, lB, lB / r


def gordon(gamma, vm):
    if gamma <= 0:
        return 0.0
    return (gamma * 1e-3) / ((vm * 1e-6) ** (1 / 3))


if __name__ == "__main__":
    rows = []
    print(f"DNA sanity check: E. coli damage/genome/generation without repair = {dna_check():.2f}")
    hdr = f"{'solvent':24s} {'T':>5s} {'copy<=':>7s} {'gap>=':>7s} {'eps':>6s} {'U':>6s} {'err_chg':>9s} {'lB/r':>6s} {'G':>5s}"
    print(hdr)
    for n, (T, eps, g, vm, rng, planet) in SOLV.items():
        cm, gap0, gap3 = kinetic_window(T)
        bm = gap0
        cc = charge_code(T, eps)
        G = gordon(g, vm)
        if cc:
            U, err, lB, ratio = cc
            print(f"{n:24s} {T:5.0f} {cm:7.1f} {bm:7.1f} {eps:6.1f} {U:6.1f} {err:9.1e} {ratio:6.2f} {G:5.2f}")
        else:
            U = err = lB = ratio = None
            print(f"{n:24s} {T:5.0f} {cm:7.1f} {bm:7.1f}  metal: fields screened in <1 A          {G:5.2f}")
        conc = concentration_penalty(T)
        net = manning_net_fraction(T, eps) if eps < 1e6 else None
        rows.append(dict(solvent=n, T=T, copy_barrier_max=cm, gap_no_repair=gap0, gap_repair_1e3=gap3,
                         conc_penalty_uM=conc, manning_net_charge_6A=net, eps=eps,
                         U_contact=U, charge_code_err=err, lB_over_r=ratio, gordon=G,
                         liquid_range=rng, planetary=planet))
    json.dump(rows, open("physics.json", "w"), indent=1)
