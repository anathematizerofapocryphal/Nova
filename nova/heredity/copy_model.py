"""Simulation 2: template copying with positional mapping, complex (codeword) letters, any recognition chemistry.

All energies in units of RT_low (the copying temperature), so results hold for any solvent/temperature; the
temperature enters only via the swing needed to release the copy, reported as T_high/T_low.

Letter = codeword of m sites over b site-types (greedy lexicode with min Hamming distance d).
Site contact (template site t, copy site x):  -(e0 + D) if matched else -e0, plus per-letter stickiness noise
  sigma*z (z ~ N(0,1), fixed per letter): promiscuity of real chemistry.
  'pair' scheme: site type j matches j^1 (complementary).  'self' scheme: j matches j (like-with-like).
Monomer at template position: G_x = -sum_sites contact - g_st + s_mono   (g_st: stacking on the growing copy,
  s_mono: translational/rotational cost at 1 M, ~11).
Selection near equilibrium, saturating at the reversibility cap K_cap = k_on*tau_lig (tau_lig = time to join the
  monomer covalently):  w_x = c_x * min(exp(-G_x), K_cap),  eps = 1 - w_correct / sum w   (mean over letters).
Occupancy by the correct monomer must be >= 0.5 (fast copying):  w_c / (1 + sum w) >= 0.5.
Release: a duplex interior position has enthalpy H = -(m*(e0+D) + g_st - strain) (all binding enthalpic, in RT_low)
  and entropy cost s_conf ~ 11 R (DNA-like); the duplex unzips near T_high = T_low * h / s_conf.
  'strain' = backbone mismatch that makes the joined duplex less stable than the monomer complex (a design trick).
Heredity: error threshold L_max = ln(10)/eps letters; information = L_max * log2(k) bits.
"""
import itertools, json, math, sys
import numpy as np

S_MONO, S_CONF, KCAP, CTOT = 11.0, 11.0, 1e11, 0.1


from functools import lru_cache


@lru_cache(None)
def lexicode(m, b, d):
    code = []
    for w in itertools.product(range(b), repeat=m):
        if all(sum(x != y for x, y in zip(w, c)) >= d for c in code):
            code.append(w)
    return np.array(code)


_z = {}


def evaluate(scheme, m, b, d, D, e0, sigma, g_st, strain, seed=0):
    code = lexicode(m, b, d)
    k = len(code)
    if k < 2:
        return None
    partner = (lambda j: j ^ 1) if scheme == "pair" else (lambda j: j)
    # template letter t is read by copy letter x; match per site if x_s == partner(t_s)
    target = np.vectorize(partner)(code)                     # the site pattern that matches each template letter
    match = (target[:, None, :] == code[None, :, :]).sum(2)  # [t, x] number of matched sites
    z = np.random.default_rng(seed).normal(size=k)
    contact = m * e0 + D * match + sigma * z[None, :]
    G = -contact - g_st + S_MONO
    c = CTOT / k
    w = c * np.minimum(np.exp(np.clip(-G, -700, 700)), KCAP)
    # correct copy letter for template t: x with all sites matched (exists: code closed under partner for pair if b even)
    correct = np.array([np.where((code == target[t]).all(1))[0][0] if ((code == target[t]).all(1)).any() else -1
                        for t in range(k)])
    if (correct < 0).any():
        return None
    wc = w[np.arange(k), correct]
    eps = float(np.mean(1 - wc / w.sum(1)))
    occ = float(np.min(wc / (1 + w.sum(1))))
    h = m * (e0 + D) + g_st - strain
    return dict(scheme=scheme, m=m, b=b, d=d, k=k, D=D, e0=e0, sigma=sigma, g_st=g_st, strain=strain,
                eps=eps, occ=occ, Lmax=math.log(10) / max(eps, 1e-300), bits=math.log(10) / max(eps, 1e-300) * math.log2(k),
                Thigh_over_Tlow=h / S_CONF)


if __name__ == "__main__":
    rows = []
    for scheme in ("pair", "self"):
        for b in (2, 4):
            for m in (1, 2, 3, 4, 6, 8):
                for d in range(1, m + 1):
                    if b ** m > 5000:
                        continue
                    for D in (0.5, 1, 2, 4, 8):
                        for e0 in (0, 1, 2):
                            for sigma in (0, 0.5, 1.0):
                                for g_st in (0, 4, 8, 12):
                                    for strain in (0, 4, 8):
                                        r = evaluate(scheme, m, b, d, D, e0, sigma, g_st, strain)
                                        if r and r["occ"] >= 0.5 and r["Thigh_over_Tlow"] > 1.0:
                                            rows.append(r)
        print(scheme, "done", len(rows), flush=True)
    json.dump(rows, open("copy_model.json", "w"))
    # best information per (scheme, per-site discrimination D, sigma) under temperature-swing budgets
    out = []
    for scheme in ("pair", "self"):
        for sigma in (0, 0.5, 1.0):
            for D in (0.5, 1, 2, 4, 8):
                line = []
                for budget in (1.05, 1.1, 1.2, 1.5, 2.0):
                    cand = [r for r in rows if r["scheme"] == scheme and r["D"] == D and r["sigma"] == sigma
                            and r["Thigh_over_Tlow"] <= budget]
                    best = max(cand, key=lambda r: r["bits"]) if cand else None
                    line.append(best)
                out.append((scheme, sigma, D, line))
                print(f"{scheme:4s} sigma={sigma:3.1f} D/site={D:3.1f} RT | " + " | ".join(
                    (f"dT/T<={b-1:.2f}: {r['bits']:.0f} bits (k={r['k']},m={r['m']},d={r['d']},eps={r['eps']:.1e})" if r else f"dT/T<={b-1:.2f}: none")
                    for b, r in zip((1.05, 1.1, 1.2, 1.5, 2.0), line)), flush=True)
