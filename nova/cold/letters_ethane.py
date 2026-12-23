"""Four-letter dative alphabet: amine N, phosphine P (bases) and R-BF2, R-BEt2 (acids). Pairs N:BF2 and P:BEt2, models NMe3/PMe3/BMeF2/BEt3.
dG_diss in liquid C2H6 interpolated linearly in T between the 94 K and 184 K composite values (C2H6 is liquid 90-184 K). Needed spread: copycycle.req, L = 3760.
Half-life = ln2/(1e10 e^(-dG/RT)). Usage: letters_ethane.py [amine [phosphine]]. Writes summary_letters_ethane_<amine>_<phosphine>.txt"""
import sys, math, dative_window as W, dative_bulky as DB
D = W.load((DB.OUT,)); R = W.R; am, ph = (sys.argv[1:] + ["NMe3", "PMe3"][len(sys.argv) - 1:])[:2]; out = []
g = lambda b, a, c: W.dG_diss(D, a, b, c)
def G(b, a, T): x, y = g(b, a, "C2H6_94"), g(b, a, "C2H6_184"); return x + (y - x) * (T - 94) / 90
def t(x, T):
    s = math.log(2) / (1e10 * math.exp(-x / (R * T)))
    for u, n in ((3.156e7, "yr"), (86400, "d"), (3600, "h"), (1, "s"), (1e-3, "ms"), (1e-6, "us")):
        if s >= u: return f"{s / u:.2g} {n}"
    return f"{s:.1g} s"
out.append(f"{am}:BF2  {ph}:BEt2 | mismatches {am}:BEt2  {ph}:BF2 | worst spread (reader chooses base / base chooses reader)  needed | half-lives {am}:BF2, {ph}:BEt2, {am}:BEt2")
for T in (94, 111, 120, 130, 140, 150, 160, 170, 184):
    a, b, m1, m2 = G(am, "BMeF2", T), G(ph, "BEt3", T), G(am, "BEt3", T), G(ph, "BMeF2", T); need = W.Cc.req(T, 3760, tau_clim_yr=1e5)["ddG_min"]
    out.append(f"{T:4d} K {a:5.1f} {b:5.1f} | {m1:5.1f} {m2:5.1f} | {min(b - m1, a - m2):5.1f} / {min(a - m1, b - m2):5.1f}   {need:5.1f} | {t(a, T)}, {t(b, T)}, {t(m1, T)}")
open(f"summary_letters_ethane_{am}_{ph}.txt", "w").write("\n".join(out) + "\n"); print("\n".join(out))
