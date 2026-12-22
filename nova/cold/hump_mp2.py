"""Usage: python hump_mp2.py [exchange name]   (identity exchange only; default Me3N/BMe3)
CP-MP2/def2-TZVP check of an exchange hump (highest scan frame), gas phase.
Barrier vs separated L' + A-L = D(A-L) - D(TS -> A + L + L'), D with full counterpoise over all fragments of each complex
and relaxed monomers. Same for B3LYP-D3 at the frame without CP, as used elsewhere. Writes exchange/mp2hump_<pair>.txt (JSON)."""
import os, sys, json, numpy as np
import val_mp2 as V, exchange as E, mp2_corr as M
n = (sys.argv[1:] or ["NMe3_x_NMe3-BMe3"])[0]; add = n.split("_x_")[1].split("@")[0]; b, a = add.split("-", 1); el = "B" if a[0] == "B" else a[:2]
assert n.split("_x_")[0] == b
out = os.path.join(E.OUT, f"mp2hump_{n}.txt"); part = out + ".part"
if os.path.exists(out):
    raise SystemExit(0)
wd = os.path.join(E.OUT, "w_" + n); P = json.load(open(os.path.join(wd, "profile.json"))); s = P["syms"]
k = max((r for r in P["rows"] if "dE_svp" in r and r["d_new"] >= r["d_old"] - 1e-3), key=lambda r: r["dE_svp"])["k"]; X = np.load(os.path.join(wd, f"f{k}.npy")); AB = [(a, tuple(x)) for a, x in zip(s, X)]
nadd = len(V.rx(add)); al = [AB[i] for i in range(nadd)]; ia = V.split(al, el)
fr = dict(A=ia, L=[i for i in range(nadd) if i not in ia], Lnew=list(range(nadd, len(AB))))
assert len(fr["A"]) == len(V.rx(a)) and len(fr["L"]) == len(fr["Lnew"]) == len(V.rx(b)), fr
C = json.load(open(part)) if os.path.exists(part) else {}
def e(tag, atoms, **kw):
    if tag not in C:
        C[tag] = V.energies(atoms, b3=False, **kw)["mp2"]; json.dump(C, open(part, "w")); print("done", tag, flush=True)
    return C[tag]
Eabc = e("abc", AB); bsse = 0.0
for t, ix in fr.items():
    bsse += e(t + "_own", [AB[i] for i in ix]) - e(t + "_cp", AB, ghost={i for i in range(len(AB)) if i not in ix})
mA, mL = M.mono(a), M.mono(b)
Dts = (mA + 2 * mL - Eabc - bsse) * V.H2KJ; Dal = json.load(open(os.path.join(M.OUT, add + ".json")))
b3 = (E.sp_tz(s, X) - M.J(add)["E_tz"] - M.J(b)["E_tz"]) * V.H2KJ
res = dict(frame=k, dE_mp2_cp=Dal["dE_mp2_cp"] - Dts, dE_b3_tz=b3, corr=Dal["dE_mp2_cp"] - Dts - b3, bsse_ts=bsse * V.H2KJ, bsse_adduct=Dal["bsse"])
json.dump(res, open(out, "w"), indent=1); print(res)
