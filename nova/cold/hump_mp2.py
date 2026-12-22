"""CP-MP2/def2-TZVP check of the Me3N + Me3B-NMe3 exchange hump (highest scan frame), gas phase.
Barrier vs separated L' + A-L = D(A-L) - D(TS -> A + L + L'), D with full counterpoise over all fragments of each complex
and relaxed monomers. Same for B3LYP-D3 at the frame without CP, as used elsewhere. Writes exchange/mp2hump_<pair>.txt (JSON)."""
import os, json, numpy as np
import val_mp2 as V, exchange as E, mp2_corr as M
n = "NMe3_x_NMe3-BMe3"; out = os.path.join(E.OUT, f"mp2hump_{n}.txt"); part = out + ".part"
if os.path.exists(out):
    raise SystemExit(0)
wd = os.path.join(E.OUT, "w_" + n); P = json.load(open(os.path.join(wd, "profile.json"))); s = P["syms"]
k = max(P["rows"], key=lambda r: r["dE_svp"])["k"]; X = np.load(os.path.join(wd, f"f{k}.npy")); AB = [(a, tuple(x)) for a, x in zip(s, X)]
nadd = len(V.rx("NMe3-BMe3")); al = [AB[i] for i in range(nadd)]; ia = V.split(al, "B")
fr = dict(A=ia, L=[i for i in range(nadd) if i not in ia], Lnew=list(range(nadd, len(AB))))
assert [len(v) for v in fr.values()] == [13, 13, 13], fr
C = json.load(open(part)) if os.path.exists(part) else {}
def e(tag, atoms, **kw):
    if tag not in C:
        C[tag] = V.energies(atoms, b3=False, **kw)["mp2"]; json.dump(C, open(part, "w")); print("done", tag, flush=True)
    return C[tag]
Eabc = e("abc", AB); bsse = 0.0
for t, ix in fr.items():
    bsse += e(t + "_own", [AB[i] for i in ix]) - e(t + "_cp", AB, ghost={i for i in range(len(AB)) if i not in ix})
mA, mL = M.mono("BMe3"), M.mono("NMe3")
Dts = (mA + 2 * mL - Eabc - bsse) * V.H2KJ; Dal = json.load(open(os.path.join(M.OUT, "NMe3-BMe3.json")))
b3 = (E.sp_tz(s, X) - M.J("NMe3-BMe3")["E_tz"] - M.J("NMe3")["E_tz"]) * V.H2KJ
res = dict(frame=k, dE_mp2_cp=Dal["dE_mp2_cp"] - Dts, dE_b3_tz=b3, corr=Dal["dE_mp2_cp"] - Dts - b3, bsse_ts=bsse * V.H2KJ, bsse_adduct=Dal["bsse"])
json.dump(res, open(out, "w"), indent=1); print(res)
