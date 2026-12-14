"""Stacking sequence -> conduction-band profile (1D tight binding along c), calibrated on SiC polytype gaps.

Sites = Si-C bilayers (0.252 nm). Electron hopping t from the c-axis effective mass (m_par ~ 0.33 m0, 4H-SiC).
On-site energy of bilayer i:  alpha*h_i + beta*h_i*(h_{i-1}+h_{i+1})/2   (h_i = 1 if hexagonal, else 0).
Valence-band offsets between polytypes are small (~0.1 eV), so the gap tracks the CB edge.
Calibration data: low-temperature excitonic gaps (Choyke & Patrick; Choyke, Hamilton & Patrick 1964).
Validation: single Shockley stacking fault in 4H-SiC, an established ~2.9 eV (420 nm) quantum-well emission line.
"""
import json, itertools
import numpy as np
from scipy.optimize import least_squares

A_NM, M_PAR = 0.252, 0.33
T_HOP = 0.0381 / M_PAR / A_NM**2          # eV, hbar^2/(2 m a^2)
GAPS = {"3C": ("inf", 2.390), "8H": ([4, 4], 2.80), "21R": ([3, 4], 2.853), "15R": ([3, 2], 2.986),
        "33R": ([3, 3, 3, 2], 3.003), "6H": ([3, 3], 3.023), "4H": ([2, 2], 3.265), "2H": ([1, 1], 3.330)}


def zhdanov_to_h(z):
    if z == "inf":
        return np.array([0])
    s = []
    for n in z:
        s += [0] * (n - 1) + [1]
    return np.array(s)


def onsite(h, a, b):
    hp, hm = np.roll(h, 1), np.roll(h, -1)
    return a * h + b * h * (hp + hm) / 2


def cb_edge_periodic(h, a, b, nk=41):
    e = onsite(h, a, b); n = len(e); best = 1e9
    for k in np.linspace(0, np.pi, nk):
        Hm = np.diag(e).astype(complex) + 2 * T_HOP * np.eye(n)
        for i in range(n):
            j = (i + 1) % n
            ph = np.exp(1j * k) if j == 0 else 1.0
            Hm[i, j] += -T_HOP * ph; Hm[j, i] += -T_HOP * np.conj(ph)
        if n == 1:
            Hm = np.array([[e[0] + 2 * T_HOP - 2 * T_HOP * np.cos(k)]])
        best = min(best, np.linalg.eigvalsh(Hm)[0])
    return best


def lowest_states(h, a, b, nstates=3):
    """finite chain with hard walls far away: returns lowest energies and the ground-state density"""
    e = onsite(h, a, b); n = len(e)
    Hm = np.diag(e + 2 * T_HOP) - T_HOP * (np.eye(n, k=1) + np.eye(n, k=-1))
    w, v = np.linalg.eigh(Hm)
    return w[:nstates], v[:, 0] ** 2


def fit():
    names = list(GAPS)
    hs = [zhdanov_to_h(GAPS[n][0]) for n in names]; y = np.array([GAPS[n][1] for n in names])
    def res(p):
        E0, a, b = p
        return np.array([E0 + cb_edge_periodic(h, a, b) for h in hs]) - y
    r = least_squares(res, [2.39, 1.5, -0.5])
    return r.x, res(r.x), names


if __name__ == "__main__":
    (E0, a, b), resid, names = fit()
    out = dict(t_hop=T_HOP, E0=E0, alpha=a, beta=b, fit={n: dict(obs=GAPS[n][1], resid=float(r)) for n, r in zip(names, resid)})
    print(f"t={T_HOP:.2f} eV  E0={E0:.3f}  alpha={a:.3f}  beta={b:.3f}  rms={np.sqrt(np.mean(resid**2))*1000:.0f} meV")
    for n, r in zip(names, resid):
        print(f"  {n:4s} obs {GAPS[n][1]:.3f}  fit {GAPS[n][1]+r:.3f}")
    # validation: Shockley faults in a 4H host (long finite chain)
    host = [2, 2] * 60
    faults = {"1SSF (3,5)": [3, 5], "2SSF (6,2)?": [6, 2], "3C lamella 8 layers (9,1)?": [9, 1]}
    E_host, _ = lowest_states(zhdanov_to_h(host), a, b)
    out["validation"] = {}
    for k, ins in faults.items():
        seq = host[:60] + ins + host[60:]
        w, rho = lowest_states(zhdanov_to_h(seq), a, b)
        depth = E_host[0] - w[0]
        Eqw = 3.265 - depth
        out["validation"][k] = dict(well_depth=float(depth), emission_est=float(Eqw))
        print(f"  4H + {k}: well depth {depth*1000:.0f} meV -> ~{Eqw:.2f} eV")
    json.dump(out, open("phenotype/band_fit.json", "w"), indent=1)
