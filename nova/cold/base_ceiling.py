"""How much free base can a dative link tolerate? No TS needed beyond the scan estimates in exchange/.
Same model as cellmodels/copycycle.py: monomer cM = 10 mM, strand Ls = 3760, R0 = k_lig cM / (Ls^2 k_dec) >= 2 exp(0.1).
Loss by exchange k_ex [B], k_ex = kT/h exp(-dG_ex/RT) per M per s, capped at diffusion (1e10).
  slow : ligation at the slowest allowed rate (G_lig_max) -> k_dec_max = kT/h exp(-floor_slow/RT); [B]max = k_dec_max/k_ex
  fast : barrierless ligation, 1e10 /M/s                  -> k_dec_max = 1e10 cM/(2 e^0.1 Ls^2);    [B]max = k_dec_max/k_ex
  own  : the free base IS the monomers' own base end ([B] = cM) with barrierless ligation: cM cancels,
         so the only condition is dG_ex >= dG_own = G_diff + RT ln(2 e^0.1 Ls^2).
Writes summary_base_ceiling.txt."""
import os, glob, json, math
import dative_window as W, lifetimes as LT
R, KB_H, CM, LS = 8.314462618e-3, 2.08366e10, 0.01, 3760
F = 2 * math.exp(0.1) * LS ** 2; WN = W.windows(); out = []
out.append("minimum dG_ex (kJ/mol) so that exchange alone stays under the decay limit")
out.append("solvent        slow lig, [B]= 1uM   1mM  10mM    1M | fast lig, own base end (any conc.)")
own = {}
for c, w in WN.items():
    T = w["T"]; RT = R * T; own[c] = RT * math.log(KB_H * T / 1e10) + RT * math.log(F)
    out.append(f"{W.SOLV[c]:12s}            " + " ".join(f"{w['floor_slow'] + RT * math.log(b):5.1f}" for b in (1e-6, 1e-3, 1e-2, 1)) + f" | {own[c]:5.1f}")
out.append(""); out.append("link (free base = its own base)    dG_ex   log10 [B]max/M slow (at dG_ex -15 / 0 / +15)   fast (-15 / 0 / +15)   dG_ex - dG_own")
for (nuc, add, c), (g, src, _) in sorted(LT.best.items(), key=lambda t: (t[0][2], t[0][1])):
    if g is None:
        continue
    T = WN[c]["T"]; RT = R * T; kslow = KB_H * T * math.exp(-WN[c]["floor_slow"] / RT); kfast = 1e10 * CM / F
    kx = lambda x: min(KB_H * T * math.exp(-x / RT), 1e10)
    v = [[math.log10(k / kx(g + d)) for d in (-15, 0, 15)] for k in (kslow, kfast)]
    out.append(f"{add:12s} {W.SOLV[c]:11s} {src:10s} {g:6.1f}   " + "   ".join(" / ".join(f"{x:6.1f}" for x in r) for r in v) + f"   {g - own[c]:+6.1f}")
open(os.path.join(W.HERE, "summary_base_ceiling.txt"), "w").write("\n".join(out) + "\n"); print("\n".join(out))
