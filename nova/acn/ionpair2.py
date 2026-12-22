"""More ion-pair placements for ionpair.py: DFT reversed the GFN2 order of its first two, so take every distinct GFN2 minimum
within 9 kJ/mol (distinct = energy or N...O / N...P distances differ). Same composite. Adds to ts/ionpair.json."""
import sys, os, re, json, math, glob
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, ts_opt as T, barrier as B
W = os.path.join(B.HERE, "work_tsopt", "ionpair"); OUT = os.path.join(T.OUT, "ionpair.json"); res = json.load(open(OUT)); ref = res["ref_separated_ions"]
B.CHARGE = 0; S = []
for f in glob.glob(W + "/[ia]*.xtbopt.xyz"):
    n = os.path.basename(f)[:-11]; sy, X, c = B.read_xyz(f); D = np.linalg.norm(X[:, None] - X[None], axis=2); i = sy.index("N"); h = np.array(sy) == "H"
    if (D[i][h] < 1.25).sum() != 4: continue
    fp = np.r_[D[i, sy.index("P")], sorted(D[i][np.array(sy) == "O"]), sorted(D[np.ix_(np.array(sy) == "C", np.array(sy) == "O")].ravel())]
    S.append((float(re.search(r"energy:\s*(-?\d+\.\d+)", c).group(1)) * B.H2KJ, n, sy, X, fp))
S.sort(key=lambda x: x[0]); pick = []
for x in S:
    if x[0] - S[0][0] < 9 and all(abs(x[0] - p[0]) > 0.3 or np.abs(x[4] - p[4]).max() > 0.15 for p in pick): pick.append(x)
done = {v["start"] for v in res["forms"]["ion pair"]}; print("distinct minima", [(p[1], round(p[0] - S[0][0], 1)) for p in pick], "done", done, flush=True)
for e, n, sy, X, _ in pick:
    if n in done: continue
    B.SOLV = " --alpb acetonitrile"; g, h = B.g_rrho(W, f"{n}.xtbopt.xyz", "h" + n); B.SOLV = ""
    d = B.dft_points(sy, X, B.EPS_NH3); G = (d["E_tz"] + d["E_d3"] + d["dG_pcm"] + g) * B.H2KJ + B.R * B.T * math.log(0.0831446 * B.T)
    res["forms"]["ion pair"].append(dict(start=n, xtb_rel=round(e - S[0][0], 1), G=G, dG_vs_ions=round(G - ref, 1), imag=len(re.findall("significant imag", h))))
    print(res["forms"]["ion pair"][-1], flush=True); json.dump(res, open(OUT, "w"), indent=1)
print("LOWEST", min(v["dG_vs_ions"] for v in res["forms"]["ion pair"]), "DONE", flush=True)
