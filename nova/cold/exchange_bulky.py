"""Task 4b (coordinator request): does steric bulk block the interchange path?
Same back-side scan as exchange.py, on two bulky links from the CH4 111 K window:
  quin + quin-BMe3   and   NEt3 + NEt3-GaMe3
Cost cut (55-57 atoms): GFN2 scan as before, B3LYP-D3/SVP/PCM single points on every 2nd frame plus the last,
then the neighbours of the DFT maximum. No TS optimisation (too slow on 1 core at this size). Instead an estimate:
  dG_act ~ dE_svp(max frame) + [G_rrho(frame) - G_rrho(adduct) - G_rrho(base)] - RT ln(0.0831 T)
The frame is not a stationary point, so this is an upper bound on dE and a rough thermal term. The same estimate is
computed for the NMe3/BMe3 pair (from exchange.py's profile) so it can be compared with that pair's real TS.
Usage: python exchange_bulky.py [name]   (resumable; writes exchange/<name>.json)"""
import os, sys, json, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import exchange as E
from exchange import B, V, H2KJ, R

PAIRS = {"quin_x_quin-BMe3": ("quin-BMe3", "quin", "B", 1.68, 1.676, 111.7),
         "NEt3_x_NEt3-GaMe3": ("NEt3-GaMe3", "NEt3", "Ga", 2.15, 1.676, 111.7),
         "NMe3_x_NMe3-BMe3": ("NMe3-BMe3", "NMe3", "B", 1.68, 1.433, 77.0)}   # estimate only, profile from exchange.py
DON = {"NMe3": "N", "PMe3": "P", "SMe2": "S", "MeCN": "N", "OMe2": "O", "NEt3": "N", "quin": "N", "py": "N", "2pic": "N",
       "26lut": "N", "PEt3": "P", "THF": "O", "THT": "S", "OEt2": "O", "SEt2": "S", "dmap": "N"}
DEND = {("B", "N"): 1.68, ("B", "P"): 1.98, ("B", "O"): 1.65, ("B", "S"): 1.95, ("Al", "N"): 2.05, ("Al", "P"): 2.50,
        ("Al", "O"): 1.95, ("Al", "S"): 2.50, ("Ga", "N"): 2.15, ("Ga", "P"): 2.50, ("Ga", "O"): 2.10, ("Ga", "S"): 2.50}
CEPS = {"N2_77": (77.0, 1.433), "CH4_94": (94.0, 1.70), "C2H6_94": (94.0, 1.94), "CH4_111": (111.7, 1.676), "C2H6_184": (184.0, 1.77)}


def make_pair(add, cond):
    """Generic identity exchange L + A-L at a solvent condition: name '<L>_x_<add>@<cond>'."""
    b, a = add.split("-", 1); el = "B" if a.startswith("B") else a[:2]; T, eps = CEPS[cond]
    name = f"{b}_x_{add}@{cond}"; PAIRS[name] = (add, b, el, DEND[(el, DON[b])], eps, T); return name


def build(add, nuc, el):
    """exchange.build generalised to O/S donors: donor = nearest atom of the base's donor element."""
    A = V.rx(add); L = V.rx(nuc); de = DON[nuc]
    sa = [s for s, _ in A]; XA = np.array([x for _, x in A]); sl = [s for s, _ in L]; XL = np.array([x for _, x in L])
    ia = sa.index(el); idn = min((i for i, s in enumerate(sa) if s == de), key=lambda i: np.linalg.norm(XA[i] - XA[ia]))
    u = (XA[ia] - XA[idn]) / np.linalg.norm(XA[ia] - XA[idn])
    heavy_nb = lambda i: sum(1 for j in range(len(sl)) if j != i and sl[j] != "H" and np.linalg.norm(XL[j] - XL[i]) < 1.9)
    d = min((i for i, s in enumerate(sl) if s == de), key=heavy_nb)
    nb = [j for j in range(len(sl)) if j != d and np.linalg.norm(XL[j] - XL[d]) < 2.0]
    lp = -sum((XL[j] - XL[d]) / np.linalg.norm(XL[j] - XL[d]) for j in nb)
    Rm = E.rot(lp, -u); best = None
    K = np.array([[0, -u[2], u[1]], [u[2], 0, -u[0]], [-u[1], u[0], 0]])
    for t in np.linspace(0, 2 * np.pi, 24, endpoint=False):
        Rt = np.eye(3) + np.sin(t) * K + (1 - np.cos(t)) * K @ K
        Xt = (XL - XL[d]) @ Rm.T @ Rt.T + XA[ia] + 3.4 * u
        m = np.linalg.norm(XA[:, None] - Xt[None], axis=2).min()
        if best is None or m > best[0]:
            best = (m, Xt)
    return sa + sl, np.vstack([XA, best[1]]), ia, len(sa) + d, idn


CONDT = {"N2_77": 77, "CH4_94": 94, "C2H6_94": 94, "CH4_111": 111.7, "C2H6_184": 184, "gas298": 298.15}


def jload(n):
    for d in (V.DV, os.path.join(HERE, "dative_bulky")):
        f = os.path.join(d, n + ".json")
        if os.path.exists(f):
            return json.load(open(f))
    raise FileNotFoundError(n)


def grr(J, T):
    return J["G_rrho"][min(J["G_rrho"], key=lambda c: abs(CONDT[c] - T))]


def run(name):
    out = os.path.join(E.OUT, ("est_" if name == "NMe3_x_NMe3-BMe3" else "") + name + ".json")
    if os.path.exists(out):
        return json.load(open(out))
    add, nuc, el, dend, eps, T = PAIRS[name]
    wd = os.path.join(E.OUT, "w_" + name); os.makedirs(wd, exist_ok=True)
    prof = os.path.join(wd, "profile.json")
    if not os.path.exists(prof):
        part = prof + ".part"
        if not os.path.exists(os.path.join(wd, "xtbscan.log")):
            syms, X, ia, idp, idn = build(add, nuc, el)
            B.write_xyz(os.path.join(wd, "c0.xyz"), syms, X)
            open(os.path.join(wd, "scan.inp"), "w").write(
                f"$constrain\n force constant=1.0\n distance: {ia+1}, {idp+1}, 3.4\n$scan\n 1: 3.4, {dend}, 18\n$end\n$opt\n engine=lbfgs\n$end\n")
            B.xtb("c0.xyz --opt --input scan.inp", wd)
            json.dump(dict(syms=syms, ia=ia, idp=idp, idn=idn), open(os.path.join(wd, "idx.json"), "w"))
        I = json.load(open(os.path.join(wd, "idx.json"))); syms = I["syms"]; ia, idp, idn = I["ia"], I["idp"], I["idn"]
        L = open(os.path.join(wd, "xtbscan.log")).read().strip().splitlines(); n = int(L[0]); fr, eg = [], []
        for i in range(0, len(L), n + 2):
            eg.append(float(L[i + 1].split()[1]))
            fr.append(np.array([[float(v) for v in b.split()[1:4]] for b in L[i + 2:i + 2 + n]]))
        rows = [dict(k=k, d_new=float(np.linalg.norm(X[ia] - X[idp])), d_old=float(np.linalg.norm(X[ia] - X[idn])),
                     dE_gfn2_rel0=(eg[k] - eg[0]) * H2KJ) for k, X in enumerate(fr)]
        for k, X in enumerate(fr):
            np.save(os.path.join(wd, f"f{k}.npy"), X)
        done = {r["k"]: r["dE_svp"] for r in json.load(open(part))["rows"] if "dE_svp" in r} if os.path.exists(part) else {}
        ref = None

        def dft(k):
            nonlocal ref
            if k in done or not (0 <= k < len(fr)):
                return
            if ref is None:
                ref = sum(E.sp_svp([s for s, _ in V.rx(m)], np.array([x for _, x in V.rx(m)]), eps) for m in (add, nuc))
            done[k] = (E.sp_svp(syms, fr[k], eps) - ref) * H2KJ
            for r in rows:
                if r["k"] in done:
                    r["dE_svp"] = done[r["k"]]
            json.dump(dict(syms=syms, ia=ia, idp=idp, idn=idn, rows=rows), open(part, "w"), indent=1)

        for k in list(range(0, len(fr), 2)) + [len(fr) - 1]:
            dft(k)
        while True:   # refine around the DFT maximum until both neighbours are known
            km = max(done, key=done.get)
            todo = [k for k in (km - 1, km + 1) if 0 <= k < len(fr) and k not in done]
            if not todo:
                break
            for k in todo:
                dft(k)
        os.replace(part, prof)
    P = json.load(open(prof)); rows = [r for r in P["rows"] if "dE_svp" in r]
    last = max(r["k"] for r in P["rows"]); sym = False
    if add.startswith(nuc + "-"):     # same base in and out: past d_new = d_old the scan only retraces the return trip under strain
        rows = [r for r in rows if r["d_new"] >= r["d_old"] - 1e-3]
    km = max(rows, key=lambda r: r["dE_svp"]); sym = km is max(rows, key=lambda r: r["k"]) and km["dE_svp"] > 0
    res = dict(name=name, T=T, eps=eps, profile=P["rows"], k_max=km["k"])
    if 0 < km["k"] < last or sym:
        Xm = np.load(os.path.join(wd, f"f{km['k']}.npy"))
        Gf, nim = E.g_rrho(wd, P["syms"], Xm, T, "fmax")
        dGth = (Gf - grr(jload(add), T) - grr(jload(nuc), T)) * H2KJ
        res.update(mechanism="highest at the symmetric 5-coordinate point (associative)" if sym else "interior maximum (interchange)", hump_dE_svp=km["dE_svp"], d_at_max=[km["d_new"], km["d_old"]],
                   thermal_term=dGth, frame_imag=nim, dG_act_est_1M=km["dE_svp"] + dGth - R * T * math.log(0.0831446 * T),
                   note="scan-frame estimate, not a TS; SVP, no MP2 correction")
    else:
        allE = [r["dE_svp"] for r in rows]
        res.update(mechanism="no interior maximum, whole path below separated L + A-L: associative, 5-coordinate adduct, no barrier"
                   if max(allE) < 0 else "no interior maximum: dissociative (barrier ~ dG_diss)")
    json.dump(res, open(out, "w"), indent=1)
    return res


if __name__ == "__main__":
    # python exchange_bulky.py [name ...]  or  python exchange_bulky.py --pair <adduct> <cond>
    names = [make_pair(sys.argv[2], sys.argv[3])] if sys.argv[1:2] == ["--pair"] else (sys.argv[1:] or list(PAIRS))
    bad = False
    for n in names:
        try:
            r = run(n); print(n, r.get("mechanism"), r.get("dG_act_est_1M"), flush=True)
        except Exception as e:
            import traceback; traceback.print_exc(); print("FAIL", n, repr(e), flush=True); bad = True
    sys.exit(1 if bad else 0)
