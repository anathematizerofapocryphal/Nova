"""Cold-liquid dative links: which Lewis pairs fit each solvent's copy-cycle window, and can they serve as letters?

Reads nova/cellmodels/dative/*.json (composite B3LYP-D3BJ/def2-TZVP // GFN2, PCM, GFN2 RRHO, 1 M).
Windows (copycycle.req, L = 3760, 1e5-yr climate, 1e3 generations):
  floor_slow = G_lig_max + gap   (coordinator's G_dec_min: ligation as slow as allowed)
  floor_fast = G_lig_diff + gap  (dative ligation is barrierless; G_lig_diff ~ diffusion, k = 1e10 /M/s)
  ceil_perm  = dG at which the unimolecular dissociation half-life reaches 4.5 Gyr. Above it the link
               never comes apart by itself and can only be recycled by displacement (see the exchange TS).
Letters: for a set of acid readers {A_i} and base letters {B_i}, reader i must prefer its own letter over
every other letter by >= ddG_min: min_j (dG[A_i,B_i] - dG[A_i,B_j]) >= ddG_min.
Usage: python dative_window.py [json]"""
import os, sys, json, math, itertools
HERE = os.path.dirname(os.path.abspath(__file__))
CM = os.path.join(HERE, "..", "cellmodels"); sys.path.insert(0, CM)
import dative as Dv, copycycle as Cc

R, H2KJ, KB_H = Dv.R, Dv.H2KJ, 2.08366e10
SOLV = {"N2_77": "N2 77 K", "CH4_94": "CH4 94 K", "C2H6_94": "C2H6 94 K", "CH4_111": "CH4 111 K", "C2H6_184": "C2H6 184 K"}


def load(extra_dirs=()):
    D = {}
    for d in (Dv.OUT,) + tuple(extra_dirs):
        for f in os.listdir(d):
            if f.endswith(".json"):
                j = json.load(open(os.path.join(d, f))); D[j["name"]] = j
    return D


def G(D, s, c):
    T = Dv.COND[c][0]
    return (D[s]["E_tz"] + D[s]["dpcm"][c] + D[s]["G_rrho"][c]) * H2KJ + R * T * math.log(0.0831446 * T)   # 1 M each


MP2 = os.path.join(HERE, "mp2corr")


def corr(k):
    """CP-MP2/TZVP minus B3LYP-D3 binding (mp2_corr.py); 0 if not computed. Set USE_MP2=0 to switch off."""
    f = os.path.join(MP2, k + ".json")
    return json.load(open(f))["corr"] if os.environ.get("USE_MP2", "1") == "1" and os.path.exists(f) else 0.0


def dG_diss(D, a, b, c, k=None):
    k = k or f"{b}-{a}"
    if not all(x in D for x in (a, b, k)):
        return None
    return G(D, a, c) + G(D, b, c) - G(D, k, c) + corr(k)


def dH_gas(D, a, b, k=None):
    k = k or f"{b}-{a}"
    if not all(x in D for x in (a, b, k)):
        return None
    return (D[a]["E_tz"] + D[b]["E_tz"] - D[k]["E_tz"] + D[a]["H_rrho_298"] + D[b]["H_rrho_298"] - D[k]["H_rrho_298"]) * H2KJ + corr(k)


def windows():
    W = {}
    for c in SOLV:
        T = Dv.COND[c][0]; q = Cc.req(T, 3760, tau_clim_yr=1e5)
        Gdiff = R * T * math.log(KB_H * T / 1e10)
        W[c] = dict(T=T, floor_slow=q["G_dec_min_at_Glig_max"], floor_fast=Gdiff + q["gap"], G_lig_max=q["G_lig_max"],
                    ddG_min=q["ddG_min"], ceil_perm=R * T * math.log(4.5e9 * 3.156e7 * KB_H * T / math.log(2)))
    return W


def tau_half_yr(dG, T):
    return math.log(2) / (KB_H * T * math.exp(-dG / (R * T))) / 3.156e7


def letter_sets(M, acids, bases, need, size, lo=-1e9, hi=1e9):
    """All (reader, letter) assignments of the given size where each reader prefers its own letter by >= need."""
    out = []
    for A in itertools.combinations(acids, size):
        for Bs in itertools.permutations(bases, size):
            if any(M.get((a, b)) is None for a in A for b in Bs) or any(not lo <= M[(a, b)] <= hi for a, b in zip(A, Bs)):
                continue
            m = min(M[(a, b)] - M[(a, b2)] for a, b in zip(A, Bs) for b2 in Bs if b2 != b)
            if m >= need:
                out.append((round(m, 1), list(zip(A, Bs))))
    return sorted(out, reverse=True)


if __name__ == "__main__":
    D = load((os.path.join(HERE, "dative_bulky"),) if os.path.isdir(os.path.join(HERE, "dative_bulky")) else ()); W = windows(); res = dict(windows=W, pairs={}, letters={})
    print("windows (kJ/mol):")
    for c, w in W.items():
        print(f"  {SOLV[c]:11s} floor_slow {w['floor_slow']:5.1f}  floor_fast {w['floor_fast']:5.1f}  ceil_perm {w['ceil_perm']:5.1f}  ddG_min {w['ddG_min']:4.1f}")
    print("\n(MP2-corrected where cold/mp2corr has the pair: marked +mp2)\npair            dH298gas " + " ".join(f"{SOLV[c]:>11s}" for c in SOLV))
    for a in Dv.ACID:
        for b in Dv.BASE:
            k = f"{b}-{a}"; h = dH_gas(D, a, b)
            if h is None:
                continue
            row, tags = [], []
            for c in SOLV:
                g = dG_diss(D, a, b, c); w = W[c]; row.append(g)
                tags.append("perm" if g > w["ceil_perm"] else "IN" if g >= w["floor_slow"] else "in*" if g >= w["floor_fast"] else "weak")
            res["pairs"][k] = dict(dH298gas=h, dG={c: g for c, g in zip(SOLV, row)}, tag=dict(zip(SOLV, tags)), nimag=D[k]["nimag"])
            print(f"{k:15s} {h:8.1f} " + " ".join(f"{g:6.1f} {t:>4s}" for g, t in zip(row, tags)) + ("  imag!" if D[k]["nimag"] else "") + ("  +mp2" if corr(k) else ""))
    for k in sorted(D):
        if "-" not in k or k in res["pairs"]:
            continue
        b, a = k.split("-", 1); h = dH_gas(D, a, b, k)
        if h is None:
            continue
        row = [dG_diss(D, a, b, c, k) for c in SOLV]
        tags = ["perm" if g > W[c]["ceil_perm"] else "IN" if g >= W[c]["floor_slow"] else "in*" if g >= W[c]["floor_fast"] else "weak" for g, c in zip(row, SOLV)]
        res["pairs"][k] = dict(dH298gas=h, dG=dict(zip(SOLV, row)), tag=dict(zip(SOLV, tags)), nimag=D[k]["nimag"], bulky=True)
        print(f"{k:15s} {h:8.1f} " + " ".join(f"{g:6.1f} {t:>4s}" for g, t in zip(row, tags)) + ("  imag!" if D[k]["nimag"] else "") + ("  +mp2" if corr(k) else "") + "  (bulky)")
    print("\nIN = above floor_slow and below ceil_perm; in* = only above floor_fast (needs fast ligation); perm = permanent")
    for c in SOLV:
        AC = sorted({k.split("-", 1)[1] for k in D if "-" in k}); BS = sorted({k.split("-", 1)[0] for k in D if "-" in k})
        M = {(a, b): dG_diss(D, a, b, c) for a in AC for b in BS if f"{b}-{a}" in D}
        res["letters"][c] = {n: letter_sets(M, list(Dv.ACID), list(Dv.BASE), W[c]["ddG_min"], n)[:5] for n in (2, 3)}
        print(f"\n{SOLV[c]}: complementary reader/letter sets with margin >= {W[c]['ddG_min']:.1f}")
        for n in (2, 3):
            for m, s in res["letters"][c][n][:3]:
                print(f"   n={n} margin {m:5.1f}: " + ", ".join(f"{a}:{b}" for a, b in s))
        for lab, lo in (("strict", W[c]["floor_slow"]), ("fast", W[c]["floor_fast"])):
            ws = letter_sets(M, AC, BS, W[c]["ddG_min"], 2, lo, W[c]["ceil_perm"])
            res["letters"].setdefault(c + "_inwindow_" + lab, ws[:5])
            print(f"   in-window ({lab}: own pair {lo:.0f}-{W[c]['ceil_perm']:.0f}) n=2 sets: " + (" | ".join(f"{m:.1f}: " + ", ".join(f"{a}:{b}" for a, b in st) for m, st in ws[:3]) or "none"))
        for a in Dv.ACID:
            v = sorted([(M[(a, b)], b) for b in Dv.BASE if M[(a, b)] is not None], reverse=True)
            if v:
                print(f"   {a:6s} spread {v[0][0] - v[-1][0]:5.1f}: " + "  ".join(f"{b} {g:.0f}" for g, b in v))
    if sys.argv[1:] == ["json"]:
        json.dump(res, open(os.path.join(HERE, "dative_window.json"), "w"), indent=1)
