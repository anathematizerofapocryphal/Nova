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
            syms, X, ia, idp, idn = E.build(add, nuc, el)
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
    km = max(rows, key=lambda r: r["dE_svp"]); last = max(r["k"] for r in P["rows"])
    res = dict(name=name, T=T, eps=eps, profile=P["rows"], k_max=km["k"])
    if 0 < km["k"] < last:
        Xm = np.load(os.path.join(wd, f"f{km['k']}.npy"))
        Gf, nim = E.g_rrho(wd, P["syms"], Xm, T, "fmax")
        dGth = (Gf - grr(jload(add), T) - grr(jload(nuc), T)) * H2KJ
        res.update(mechanism="interior maximum (interchange)", hump_dE_svp=km["dE_svp"], d_at_max=[km["d_new"], km["d_old"]],
                   thermal_term=dGth, frame_imag=nim, dG_act_est_1M=km["dE_svp"] + dGth - R * T * math.log(0.0831446 * T),
                   note="scan-frame estimate, not a TS; SVP, no MP2 correction")
    else:
        res.update(mechanism="no interior maximum: dissociative (barrier ~ dG_diss)")
    json.dump(res, open(out, "w"), indent=1)
    return res


if __name__ == "__main__":
    for n in (sys.argv[1:] or list(PAIRS)):
        try:
            r = run(n); print(n, r.get("mechanism"), r.get("dG_act_est_1M"), flush=True)
        except Exception as e:
            import traceback; traceback.print_exc(); print("FAIL", n, repr(e), flush=True)
