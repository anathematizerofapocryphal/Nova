"""Usage: python hump_tz.py [exchange name ...]   Corrects the exchange estimates for basis set: the scans use B3LYP-D3/def2-SVP, which overbinds
crowded frames. At the highest frame up to the symmetric point, and at the symmetric point itself:
  dE = B3LYP-D3/TZVP gas + (SVP PCM shift) [+ MP2 shift where exchange/mp2hump_* exists], all against separated L + A-L.
dG_ex = dE + thermal term - RT ln(0.0831446 T). Writes exchange/tz_<name>.txt (JSON), resumes from .part."""
import os, sys, json, glob, math, numpy as np
import exchange as E, exchange_bulky as XB, val_mp2 as V
R, H = E.R, E.H2KJ
allf = [f for f in glob.glob(os.path.join(E.OUT, "*_x_*.json"))]
size = lambda n: len(json.load(open(os.path.join(E.OUT, "w_" + n, "profile.json")))["syms"])
names = sys.argv[1:] or sorted({os.path.basename(f)[:-5].replace("est_", "") for f in allf}, key=size)
for n in names:
    out = os.path.join(E.OUT, f"tz_{n}.txt"); part = out + ".part"
    if os.path.exists(out): continue
    wd = os.path.join(E.OUT, "w_" + n); P = json.load(open(os.path.join(wd, "profile.json"))); s = P["syms"]; add = n.split("_x_")[1].split("@")[0]; nuc = n.split("_x_")[0]
    f = os.path.join(E.OUT, n + ".json"); f = f if os.path.exists(f) else os.path.join(E.OUT, f"est_{n}.json"); J = json.load(open(f)); T, eps = J["T"], J["eps"]
    C = json.load(open(part)) if os.path.exists(part) else {}
    def c(k, fn):
        if k not in C: C[k] = fn(); json.dump(C, open(part, "w"))
        return C[k]
    rows = [r for r in P["rows"] if "dE_svp" in r and r["d_new"] >= r["d_old"] - 1e-3]
    top, sym = max(rows, key=lambda r: r["dE_svp"])["k"], max(r["k"] for r in rows); res = dict(name=n, T=T)
    mono = lambda m: ([a for a, _ in V.rx(m)], np.array([x for _, x in V.rx(m)]))
    gsep = sum(c("svpgas_" + m, lambda: E.sp_svp(*mono(m), 1.0)) for m in (add, nuc))
    for tag, k in (("top", top), ("sym", sym)):
        X = np.load(os.path.join(wd, f"f{k}.npy")); r = next(r for r in rows if r["k"] == k)
        tz = (c(f"tz_{k}", lambda: E.sp_tz(s, X)) - XB.jload(add)["E_tz"] - XB.jload(nuc)["E_tz"]) * H
        sg = (c(f"svpgas_{k}", lambda: E.sp_svp(s, X, 1.0)) - gsep) * H
        th = c(f"th_{k}", lambda: (E.g_rrho(wd, s, X, T, "tz" + tag)[0] - XB.grr(XB.jload(add), T) - XB.grr(XB.jload(nuc), T)) * H)
        dE = tz + r["dE_svp"] - sg; mf = os.path.join(E.OUT, f"mp2hump_{n}.txt"); m = json.load(open(mf)) if os.path.exists(mf) else {}
        res[tag] = dict(k=k, d_new=r["d_new"], d_old=r["d_old"], dE_svp_pcm=r["dE_svp"], dE_svp_gas=sg, dE_tz_gas=tz, dE_tz_pcm=dE, thermal=th, dG_ex_b3tz=dE + th - R * T * math.log(0.0831446 * T))
        if m.get("frame") == k:
            res[tag].update(dG_ex_mp2cp=res[tag]["dG_ex_b3tz"] + m["corr"], dG_ex_mp2nocp=res[tag]["dG_ex_b3tz"] + m["corr"] - m["bsse_ts"] + m["bsse_adduct"])
    json.dump(res, open(out, "w"), indent=1); print(json.dumps(res), flush=True)
