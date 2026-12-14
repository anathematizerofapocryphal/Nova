"""A6 copy speed vs decay vs error, and A8 dissipation floor, for a strand of L letters (alphabet 4).
Copy: processive, one letter per catalysed ligation, k_lig = (kT/h) exp(-G_lig/RT) [M] (pseudo first order).
Decay: k_dec per link = (kT/h) exp(-G_dec/RT) (solvolysis, solvent included). Strand breaks at L*k_dec.
R0 = copies finished per strand lifetime = k_lig / (L^2 k_dec). Error per letter e = 3 exp(-ddG/RT) (no proofreading).
Survival (Eigen with decay): ln R0 > e L. Generation time must fit the climate window: L/k_lig < tau_clim / N_gen.
A8 floor: the drive per link must be >= RT ln(k_lig/k_dec_max), with k_dec_max from R0 = exp(eL) -> RT(2 ln L + eL).
Prints, per T: largest allowed G_lig, required barrier gap G_dec - G_lig, required ddG, and minimum drive per link."""
import json, numpy as np
R, KB_H = 8.314462618e-3, 2.08366e10
TS = {"N2 77K": 77, "CH4 111K": 111, "C2H6 184K": 184, "H2S 200K": 200, "NH3 240K": 240, "SO2 240K": 240,
      "H2SO4 298K": 298, "S8 400K": 400}
def req(T, L, cM=0.01, tau_clim_yr=1e5, Ngen=1e3, Lseg=None):
    RT = R * T; Ls = Lseg or L
    tg = tau_clim_yr * 3.156e7 / Ngen
    Glig_max = RT * np.log(KB_H * T * cM * tg / Ls)                 # copy of one segment within one generation
    e_ok = 0.1 / Ls                                                   # aim: 10 % of copies carry an error
    ddG = RT * np.log(3 / e_ok)
    drive = RT * (2 * np.log(Ls) + e_ok * Ls + np.log(2))            # R0 >= 2 exp(eL)
    gap = drive - RT * np.log(cM)                                     # G_dec - G_lig
    return dict(T=T, L=L, Lseg=Ls, G_lig_max=Glig_max, G_dec_min_at_Glig_max=Glig_max + gap, gap=gap, ddG_min=ddG,
                drive_min_per_link=drive, link_halflife_min_s=np.log(2) / (KB_H * T * np.exp(-(Glig_max + gap) / RT)))
if __name__ == "__main__":
    out = []
    for name, T in TS.items():
        for L, seg in ((1e3, None), (1e4, None), (1e5, None), (1e5, 1e3)):
            d = req(T, L, Lseg=seg); d["solvent"] = name; out.append(d)
    print(f"{'solvent':11s} {'L':>6s} {'seg':>6s} {'Glig_max':>8s} {'Gdec_min':>8s} {'gap':>6s} {'ddG':>6s} {'drive':>6s}  link t1/2 min")
    for d in out:
        print(f"{d['solvent']:11s} {d['L']:6.0e} {d['Lseg']:6.0e} {d['G_lig_max']:8.1f} {d['G_dec_min_at_Glig_max']:8.1f} "
              f"{d['gap']:6.1f} {d['ddG_min']:6.1f} {d['drive_min_per_link']:6.1f}  {d['link_halflife_min_s']/3.156e7:.1e} yr")
    json.dump(out, open("copycycle.json", "w"), indent=1)
