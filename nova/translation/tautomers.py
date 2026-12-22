"""Is every species in the link tables in its most stable tautomer? (PN1's product was not: 10.9 kJ/mol, 22 Dec.)
Species: all reactants and products of linkchem.py and solvolysis/reactions.py. Alternatives: every 1,3-H shift, closed
under repetition, plus the N-B-N proton shift. xTB screens; forms within CUT get the same DFT composite as the tables.
Every optimised geometry must still have the bonds of its SMILES, or it is dropped (and logged).
Usage: python tautomers.py xtb|dft   -> tautomers.json (ddG < 0 = the alternative is more stable than the form used)"""
import sys, os, json
sys.path[:0] = [os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", d) for d in ("solvolysis", "translation", "acn")]
import numpy as np
from rdkit import Chem, RDLogger
import run as RUN
from linkchem import REACT
from reactions import SOLVENTS
from ts_opt import RCOV
RDLogger.DisableLog("rdApp.*"); CUT = 40.0; H2KJ = 2625.4996; OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "tautomers.json")
rx = [("NH3", n, r, p) for n, (r, p) in REACT.items()] + [(s, n, r, p) for n, s, r, p in RUN.reactions()]
can = Chem.CanonSmiles
EXTRA = {"C[NH2+][BH2-]N": ["CN[BH2-][NH3+]"]}


def shifts(smi):
    """All 1,3-H shifts H-X-Y=Z -> X=Y-Z-H (X,Z in N,O,S,C; Y in C,N,P,S,B,Si), repeated until closed (max 40)."""
    seen={can(smi)}; todo=[can(smi)]
    while todo and len(seen)<40:
        m=Chem.AddHs(Chem.MolFromSmiles(todo.pop()))
        for b in m.GetBonds():
            if b.GetBondType()!=Chem.BondType.DOUBLE: continue
            for y,z in ((b.GetBeginAtom(),b.GetEndAtom()),(b.GetEndAtom(),b.GetBeginAtom())):
                if z.GetSymbol() not in "NOSC" or y.GetSymbol() not in("C","N","P","S","B","Si"): continue
                for x in y.GetNeighbors():
                    if x.GetIdx()==z.GetIdx() or x.GetSymbol() not in "NOSC" or m.GetBondBetweenAtoms(x.GetIdx(),y.GetIdx()).GetBondType()!=Chem.BondType.SINGLE: continue
                    h=[a for a in x.GetNeighbors() if a.GetSymbol()=="H"]
                    if not h: continue
                    w=Chem.RWMol(m); w.RemoveBond(x.GetIdx(),h[0].GetIdx()); w.AddBond(z.GetIdx(),h[0].GetIdx(),Chem.BondType.SINGLE)
                    w.GetBondBetweenAtoms(x.GetIdx(),y.GetIdx()).SetBondType(Chem.BondType.DOUBLE); w.GetBondBetweenAtoms(y.GetIdx(),z.GetIdx()).SetBondType(Chem.BondType.SINGLE)
                    try:
                        Chem.SanitizeMol(w); n=can(Chem.MolToSmiles(Chem.RemoveHs(w)))
                    except Exception: continue
                    if n not in seen: seen.add(n); todo.append(n)
    return sorted(seen-{can(smi)})


def intact(smi):
    m = Chem.AddHs(Chem.MolFromSmiles(smi)); L = RUN.load(smi)["xyz"].strip().splitlines()[2:]
    sy = [l.split()[0] for l in L]; X = np.array([[float(v) for v in l.split()[1:4]] for l in L])
    if sy != [a.GetSymbol() for a in m.GetAtoms()]: return False
    D = np.linalg.norm(X[:, None] - X[None], axis=2)
    for i in range(len(sy)):
        for j in range(i):
            r = D[i, j] / (RCOV[sy[i]] + RCOV[sy[j]]); b = m.GetBondBetweenAtoms(i, j) is not None
            if (b and r > 1.35) or (not b and r < 1.15 and not sy[i] == sy[j] == "H"): return False
    return True


def Grr(s, T): d = RUN.load(s)["G_rrho"]; return d[min(d, key=lambda k: abs(float(k) - T))]
def Gx(s, T): return (RUN.load(s)["E_xtb"] + Grr(s, T)) * H2KJ
def Gd(s, sv):
    d = RUN.load(s); return (d["E_gas"] + d["E_d3"] + d["dG_pcm_svp"][sv] + Grr(s, SOLVENTS[sv][1])) * H2KJ


need = {}
for sv, _, r, p in rx:
    for s in r + p: need.setdefault(s, set()).add(sv)
fam = {s: [t for t in shifts(s) if "[SH" not in t and "[PH" not in t] + EXTRA.get(s, []) for s in need}
fam = {s: v for s, v in fam.items() if v}
res = json.load(open(OUT)) if os.path.exists(OUT) else {}
if sys.argv[1] == "xtb":
    for s, v in sorted(fam.items(), key=lambda x: len(x[0])):
        res[s] = {}
        for t in [s] + v:
            st = RUN.run_xtb(t)[1]; ok = "FAILED" not in st and "G_rrho" in RUN.load(t) and intact(t)
            res[s][t] = dict(intact=ok, ddG_xtb=round(Gx(t, 240.0) - Gx(s, 240.0), 1) if ok or t == s else None)
        print(s, {k: (x["ddG_xtb"] if x["intact"] else "NOT INTACT") for k, x in res[s].items() if k != s}, "" if res[s][s]["intact"] else "ORIGINAL NOT INTACT", flush=True)
        json.dump(res, open(OUT, "w"), indent=1)
else:
    import pyscf.lib as L
    _nt = L.num_threads; L.num_threads = lambda n=None: _nt(1)
    for s in sorted(res, key=len):
        c = [t for t, x in res[s].items() if t != s and x["intact"] and x["ddG_xtb"] < CUT]
        if not c: continue
        for t in [s] + c: RUN.run_dft(t, need[s])
        for t in c:
            res[s][t]["ddG"] = {sv: round(Gd(t, sv) - Gd(s, sv), 1) for sv in sorted(need[s])}
            print(s, "->", t, res[s][t]["ddG"], "<<< LOWER" if min(res[s][t]["ddG"].values()) < 0 else "", flush=True)
        json.dump(res, open(OUT, "w"), indent=1)
    low = lambda s, sv: min([0.0] + [x["ddG"][sv] for x in res.get(s, {}).values() if "ddG" in x])
    ch = [dict(solvent=sv, reaction=n, shift=round(sum(low(s, sv) for s in p) - sum(low(s, sv) for s in r), 1)) for sv, n, r, p in rx]
    res["_reaction_shifts"] = [c for c in ch if abs(c["shift"]) >= 1]
    json.dump(res, open(OUT, "w"), indent=1); print("DONE reactions shifted by >= 1 kJ/mol:", len(res["_reaction_shifts"])); [print("  ", c) for c in res["_reaction_shifts"]]
