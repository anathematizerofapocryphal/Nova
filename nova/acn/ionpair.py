"""Free energy of the contact pair NH4+ ... (MeO)2PO2- in NH3 (240 K, 1 M), the resting state for sn2C_diester_NH4pair.
Also the proton-shifted form (acid ... NH3), because without solvent the proton moves over.
Starts: 16 random placements per form, GFN2 + ALPB acetonitrile (gas-phase xTB cannot hold ions). The best 2 of each form get
the DFT composite used everywhere else (B3LYP-D3/TZVP gas + PCM(NH3) + GFN2 RRHO; here the RRHO is taken in ALPB, where the
geometry is a minimum).  -> ts/ionpair.json ; dG < 0 = pair more stable than separate species."""
import sys, os, re, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, ts_opt as T, barrier as B
from rdkit import Chem
from rdkit.Chem import AllChem
W = os.path.join(B.HERE, "work_tsopt", "ionpair"); os.makedirs(W, exist_ok=True); OUT = os.path.join(T.OUT, "ionpair.json")
RT = B.R * B.T; ref = T.cat_G("COP(=O)([O-])OC") + T.cat_G("[NH4+]"); B.CHARGE = 0; B.SOLV = " --alpb acetonitrile"; rng = np.random.default_rng(5); C = {}
for form, a, b in (("ion pair", "COP(=O)([O-])OC", "[NH4+]"), ("acid + NH3", "COP(=O)(O)OC", "N")):
    ms = [Chem.AddHs(Chem.MolFromSmiles(x)) for x in (a, b)]
    ka = list(AllChem.EmbedMultipleConfs(ms[0], 8, randomSeed=7)); AllChem.EmbedMolecule(ms[1], randomSeed=7)
    sy = [x.GetSymbol() for m in ms for x in m.GetAtoms()]; ip = sy.index("P"); nN = ms[0].GetNumAtoms()
    for t in range(16):
        XA = ms[0].GetConformer(ka[t % len(ka)]).GetPositions(); XB = ms[1].GetConformer().GetPositions(); XB = XB - XB[0]
        o = [x.GetIdx() for x in ms[0].GetAtomWithIdx(ip).GetNeighbors() if x.GetSymbol() == "O" and x.GetDegree() == (1 if form == "ion pair" else 2) and (form == "ion pair" or any(y.GetSymbol() == "H" for y in x.GetNeighbors()))]
        o = o[t % len(o)]; q = [y.GetIdx() for y in ms[0].GetAtomWithIdx(o).GetNeighbors() if y.GetSymbol() == "H"]
        u = (XA[q[0]] - XA[o]) if q else (XA[o] - XA[ip]); u = u / np.linalg.norm(u) + 0.5 * rng.normal(size=3); u /= np.linalg.norm(u)
        Q, _ = np.linalg.qr(rng.normal(size=(3, 3))); X = np.vstack([XA, XB @ Q + XA[o] + 2.8 * u]); n = f"{form[0]}{t}"
        B.write_xyz(f"{W}/{n}.xyz", sy, X); e = re.findall(r"TOTAL ENERGY\s+(-?\d+\.\d+)", B.xtb(f"{n}.xyz --opt tight --namespace {n}", W))
        if not e or not os.path.exists(f"{W}/{n}.xtbopt.xyz"): continue
        Y = B.read_xyz(f"{W}/{n}.xtbopt.xyz")[1]; D = np.linalg.norm(Y[:, None] - Y[None], axis=2); h = np.array(sy) == "H"
        nh = int((D[nN][h] < 1.25).sum()); now = "ion pair" if nh == 4 else "acid + NH3" if nh == 3 else f"NH{nh}?"
        C.setdefault(now, []).append((float(e[-1]) * B.H2KJ, n, sy))
print({k: sorted(round(e - min(x[0] for v in C.values() for x in v), 1) for e, _, _ in v) for k, v in C.items()}, flush=True)
res = dict(ref_separated_ions=ref, forms={})
for form, v in C.items():
    pick = []
    for e, n, sy in sorted(v, key=lambda x: x[0]):
        if all(abs(e - p[0]) > 0.3 for p in pick) and len(pick) < 2: pick.append((e, n, sy))
    for e, n, sy in pick:
        X = B.read_xyz(f"{W}/{n}.xtbopt.xyz")[1]; B.SOLV = " --alpb acetonitrile"; g, h = B.g_rrho(W, f"{n}.xtbopt.xyz", "h" + n); B.SOLV = ""
        d = B.dft_points(sy, X, B.EPS_NH3); G = (d["E_tz"] + d["E_d3"] + d["dG_pcm"] + g) * B.H2KJ + RT * math.log(0.0831446 * B.T)
        res["forms"].setdefault(form, []).append(dict(start=n, xtb_rel=round(e - min(x[0] for x in v), 1), G=G, dG_vs_ions=round(G - ref, 1), imag=len(re.findall("significant imag", h))))
        print(form, res["forms"][form][-1], flush=True); json.dump(res, open(OUT, "w"), indent=1)
print("DONE", flush=True)
