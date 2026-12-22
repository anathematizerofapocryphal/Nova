"""Is the GFN2-lowest conformer also lowest in the DFT composite, for the neutral reference (MeO)3PO? Best 3 distinct of 16.
(The anion (MeO)2PO2- has only 2 distinct GFN2 conformers; both are done: same order, 1.2 kJ/mol apart.) -> ts/refconf.json"""
import sys, os, re, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "solvolysis"))
import ts_opt as T, barrier as B, analyze
from rdkit import Chem
from rdkit.Chem import AllChem
s = "COP(=O)(OC)OC"; W = os.path.join(B.HERE, "work_tsopt", "refconf"); os.makedirs(W, exist_ok=True); B.CHARGE = 0; B.SOLV = ""
m = Chem.AddHs(Chem.MolFromSmiles(s)); sy = [a.GetSymbol() for a in m.GetAtoms()]; E = []
for c in AllChem.EmbedMultipleConfs(m, 16, randomSeed=7):
    B.write_xyz(f"{W}/c{c}.xyz", sy, m.GetConformer(c).GetPositions())
    e = re.findall(r"TOTAL ENERGY\s+(-?\d+\.\d+)", B.xtb(f"c{c}.xyz --opt tight --namespace c{c}", W)); E.append((float(e[-1]) * B.H2KJ, c))
E.sort(); pick = []
for e, c in E:
    if all(e - p[0] > 0.3 for p in pick) and len(pick) < 3: pick.append((e, c))
print("GFN2, relative:", [round(e - E[0][0], 1) for e, _ in E], flush=True)
tab = analyze.G_solute(s, "NH3"); out = []
for e, c in pick:
    g, h = B.g_rrho(W, f"c{c}.xtbopt.xyz", f"h{c}"); d = B.dft_points(sy, B.read_xyz(f"{W}/c{c}.xtbopt.xyz")[1], B.EPS_NH3)
    G = (d["E_tz"] + d["E_d3"] + d["dG_pcm"] + g) * B.H2KJ + B.R * B.T * math.log(0.0831446 * B.T)
    out.append(dict(xtb_rel=round(e - E[0][0], 1), G=G, dG_vs_reference_used=round(G - tab, 1))); print(out[-1], flush=True); json.dump(out, open(os.path.join(T.OUT, "refconf.json"), "w"), indent=1)
print("DONE", flush=True)
