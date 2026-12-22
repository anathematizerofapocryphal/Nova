"""Engineered cold-liquid backbones (coordinator request, 15 Dec, 11:20): shell-coated 4-mers, validation
references with known delta, and solvent-group dimer energies for l12 = 1 - e12/sqrt(e11 e22).
Atom-map numbers in the design SMILES label each atom's role: 1 backbone, 2 shell, 3 letter, 4 alkyl (Me, caps)."""
import os, json, numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

def mapped(frag, cls):
    """'*CC(F)(F)F' -> '[CH2:2][CH2:2][C:2]([F:2])([F:2])[F:2]' (branch text with role labels)"""
    m = Chem.MolFromSmiles(frag); d = [a.GetIdx() for a in m.GetAtoms() if a.GetAtomicNum() == 0][0]
    for a in m.GetAtoms():
        if a.GetAtomicNum(): a.SetAtomMapNum(cls)
    s = Chem.MolToSmiles(m, rootedAtAtom=d)
    return s[3:] if s.startswith("[*]") else s[1:]

# low-delta shells (attachment '*'); TFE only where an alkoxy group is normal chemistry (phosphazene)
SHELLS = {"SiMe3": "*C[Si](C)(C)C", "hyp": "*C[Si]([Si](C)(C)C)([Si](C)(C)C)[Si](C)(C)C",
          "nPe": "*CC(C)(C)C", "TFP": "*CCC(F)(F)F", "TFE": "*OCC(F)(F)F",
          "PF4": "*CCC(F)(F)C(F)(F)C(F)(F)C(F)(F)F"}
LET = ["*CSC", "*CC#N", "*c1ccco1", "*CC(C)C"]          # same four residues as the APOLAR set
BB = {  # unit template: X = shell slot, Y = letter-or-shell slot
    "siloxane": "[Si:1]({X})({Y})[O:1]", "carbosilane": "[Si:1]({X})({Y})[CH2:1]", "silane": "[Si:1]({X})({Y})",
    "phosphazene": "[P:1]({X})({Y})=[N:1]", "phosphinoborane": "[P+:1]({X})({Y})[BH2-:1]",
    "phosphoramidate": "[N:1]({X})[P:1](=[O:1])({Y})[O:1][CH2:1]"}
FLUORO = {"phosphazene": "TFE"}                        # fluoro shell per backbone (default TFP)

def design(bb, shell, lv):
    """L4: every unit (shell, letter); L2: letters on units 1 and 3, units 2 and 4 (shell, shell)"""
    sh = mapped(SHELLS[shell], 2); L = [mapped(r, 3) for r in LET]
    Y = L if lv == "L4" else [L[0], sh, L[1], sh]
    return "[CH3:4]" + "".join(BB[bb].format(X=sh, Y=y) for y in Y) + "[CH3:4]"

def design8(key):
    """8-mer of a design (unit pattern repeated twice) for explicit-solvent MD"""
    bb, shell, lv = key.split(":"); sh = mapped(SHELLS[shell], 2); L = [mapped(r, 3) for r in LET]
    Y = (L if lv == "L4" else [L[0], sh, L[1], sh]) * 2
    return "[CH3:4]" + "".join(BB[bb].format(X=sh, Y=y) for y in Y) + "[CH3:4]"

def build_eng8(key):
    """(mol with Hs, [(residue, backbone atom idx)], smiles) like foldscreen.build, for task_md"""
    smi = design8(key); m = Chem.AddHs(Chem.MolFromSmiles(smi))
    bbat = [a.GetIdx() for a in m.GetAtoms() if a.GetAtomMapNum() == 1]; per = len(bbat) // 8
    return m, [(k // per, i) for k, i in enumerate(bbat)], smi

MDX = [f"{bb}:{FLUORO.get(bb, 'TFP') if s == 'F' else 'SiMe3'}:L4" for bb in
       ("phosphazene", "siloxane", "carbosilane", "silane", "phosphinoborane", "phosphoramidate") for s in ("SiMe3", "F")]

ENG = {}
for bb in BB:
    F = FLUORO.get(bb, "TFP")
    for sh in ("SiMe3", F, "nPe"): ENG[f"{bb}:{sh}:L4"] = design(bb, sh, "L4")
    for sh in ("SiMe3", F): ENG[f"{bb}:{sh}:L2"] = design(bb, sh, "L2")
for bb in ("siloxane", "phosphazene"):
    for sh in ("hyp", "PF4"): ENG[f"{bb}:{sh}:L4"] = design(bb, sh, "L4")

# validation references (delta exp MPa^0.5, range); fluorosilicone 9.6 (cal/cm3)^0.5 per Gelest, units unconfirmed
REFS = {"C6F14": ("FC(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F", 12.1, (11.9, 12.3)),
        "TMS": ("C[Si](C)(C)C", 12.4, (12.2, 12.7)), "neopentane": ("CC(C)(C)C", 12.9, (12.7, 13.1)),
        "PIB": ("CC(C)(C)CC(C)(C)CC(C)(C)CC(C)(C)C", 16.0, (15.8, 16.5)),
        "PFPE": ("FC(F)(F)C(F)(F)C(F)(F)OC(F)(C(F)(F)F)C(F)(F)OC(F)(C(F)(F)F)C(F)(F)OC(F)(F)C(F)(F)F", 12.5, (12.0, 13.0)),
        "FSi": ("C[Si](C)(CCC(F)(F)F)O[Si](C)(CCC(F)(F)F)O[Si](C)(CCC(F)(F)F)O[Si](C)(C)C", 19.6, (18.5, 20.0))}

# dimer models: 4 cold solvents and the groups the designs expose
SOLV4 = {"N2": "N#N", "CH4": "C", "C2H6": "CC", "CO2": "O=C=O"}
GRP = {"TMS": "C[Si](C)(C)C", "neoP": "CC(C)(C)C", "CF3Me": "CC(F)(F)F", "CF4": "FC(F)(F)F", "C2F6": "FC(F)(F)C(F)(F)F",
       "HMDSO": "C[Si](C)(C)O[Si](C)(C)C", "PNMe": "CN=P(C)(C)C", "PBH3": "C[P+](C)(C)[BH3-]", "TMP": "COP(=O)(OC)OC",
       "PAm": "CNP(C)(=O)OC", "DME": "COC", "acetone": "CC(C)=O", "MeCN": "CC#N", "Me2S": "CSC",
       "furan": "c1ccoc1", "iBu": "CC(C)C"}
DMOL = {**SOLV4, **GRP}
def dim_pairs():
    S, G = list(SOLV4), list(GRP)
    return ([(a, a) for a in S + G] + [(S[i], S[j]) for i in range(4) for j in range(i + 1, 4)] +
            [(s, g) for s in S for g in G])


def task_dim(a, b, wd, RES, h):
    """eps = -E_int of the best dimer: 8 random GFN2 starts, then wB97M-V/def2-TZVP counterpoise single points
    on the best GFN2 geometry (and the second if within 10%). Partial results are saved after every step."""
    from pyscf import gto, dft, lib
    lib.num_threads(1)
    path = os.path.join(RES, f"dim_{a}_{b}.partial.json")
    d = json.load(open(path)) if os.path.exists(path) else {}
    rng = np.random.default_rng(7)
    if "geoms" not in d:
        mon = {}
        for k in {a, b}:
            E, syms, X, m = h.opt_single(DMOL[k], os.path.join(wd, f"m_{k}"), nconf=3, gfn="--gfn 2")
            mon[k] = (E, syms, X - X.mean(0), Chem.GetFormalCharge(m))
        (EA, SA, XA, _), (EB, SB, XB, _) = mon[a], mon[b]
        got = []
        for k in range(8):
            Y = XB @ h.rot(rng).T; u = rng.normal(size=3); u /= np.linalg.norm(u); r = 0.0
            while np.min(np.linalg.norm(XA[:, None] - (Y + r * u)[None], axis=2)) < 3.0: r += 0.1
            w = os.path.join(wd, f"d{k}"); os.makedirs(w, exist_ok=True)
            open(os.path.join(w, "s.xyz"), "w").write(h.xyz(SA + SB, np.vstack([XA, Y + r * u])))
            E = h.run_xtb(w, "s.xyz --gfn 2 --opt")
            if E is None or not os.path.exists(os.path.join(w, "xtbopt.xyz")): continue
            Z = h.read_xyz_frames(os.path.join(w, "xtbopt.xyz"), len(SA) + len(SB))[0]
            if np.min(np.linalg.norm(Z[:len(SA), None] - Z[None, len(SA):], axis=2)) < 1.7: continue  # reacted
            got.append((E - EA - EB, Z.tolist()))
        got.sort(key=lambda g: g[0])
        keep = [g for g in got[:2] if g[0] <= 0.9 * got[0][0]] if got else []
        d = dict(syms=SA + SB, nA=len(SA), eps_gfn2=-got[0][0], geoms=[g[1] for g in keep],
                 eint_gfn2=[g[0] for g in keep], eint_dft={}); h.save(path, d)
    mx = int(os.environ.get("PYSCF_MAX_MEMORY", "3000")); nA = d["nA"]
    def sp(tag, ghost):
        if tag in d["eint_dft"]: return d["eint_dft"][tag]
        X = d["geoms"][int(tag[1])]
        atoms = [(("ghost-" + s) if ghost(i) else s, p) for i, (s, p) in enumerate(zip(d["syms"], X))]
        mol = gto.M(atom=atoms, basis="def2-tzvp", verbose=0, max_memory=mx)
        mf = dft.RKS(mol, xc="wb97m-v").density_fit(); mf.nlcgrids.level = 1; mf.conv_tol = 1e-9; mf.max_cycle = 200
        mf.chkfile = os.path.join(wd, f"{tag}.chk")
        if os.path.exists(mf.chkfile): mf.init_guess = "chk"
        e = mf.kernel()
        if not mf.converged: raise RuntimeError(f"SCF {tag} not converged")
        d["eint_dft"][tag] = e; h.save(path, d); return e
    eps = []
    for g in range(len(d["geoms"])):
        eAB = sp(f"g{g}AB", lambda i: False); eA = sp(f"g{g}A", lambda i: i >= nA); eB = sp(f"g{g}B", lambda i: i < nA)
        eps.append(-(eAB - eA - eB) * h.HART)
    return dict(a=a, b=b, eps_dft_kJ=max(eps), eps_dft_all=eps, eps_gfn2_kJ=d["eps_gfn2"], eint_gfn2=d["eint_gfn2"],
                syms=d["syms"], nA=nA, geoms=d["geoms"])


# ---- dim2 (22 Dec): replaces dim. Checks on N2-N2 and C2H6-C2H6 showed (a) the GFN2 distance is too short for N2 (DFT eps -0.41 at
# the GFN2 geometry, +1.04 at +0.4 A) and N2 even bonds to P-N groups in GFN2; (b) 8 starts miss the best minimum (C2H6: 2.6 vs 4.1 kJ).
DMOL.update({"MeOH": "CO", "AcNH2": "CC(N)=O"})        # core groups of the two-population designs (CH2OH, amide)
GRP2 = ["iBu", "neoP", "TMS", "CF3Me", "MeCN", "Me2S", "furan", "HMDSO", "PNMe"]
VDW = {"H": 1.10, "C": 1.70, "N": 1.55, "O": 1.52, "F": 1.47, "Si": 2.10, "P": 1.80, "S": 1.80, "B": 1.92}
def dim2_pairs():
    """order: solvent pairs, isobutane (calibration), polar core groups and SiMe3 in CH4 and C2H6, then everything else"""
    S = list(SOLV4); hot = ["iBu", "MeOH", "AcNH2", "MeCN", "TMS"]
    out = [(a, a) for a in S] + [(S[i], S[j]) for i in range(4) for j in range(i + 1, 4)]
    for g in hot: out += [(g, g), ("CH4", g), ("C2H6", g)]
    for g in hot + [x for x in GRP2 if x not in hot]: out += [(g, g)] + [(s, g) for s in ("CH4", "C2H6", "N2", "CO2")]
    return list(dict.fromkeys(out))


def task_dim2(a, b, wd, RES, h):
    """eps = max over a rigid radial DFT scan (wB97M-V/def2-TZVP, counterpoise) of the best of 40 GFN2-optimised starts.
    Starts whose closest contact is under 0.80 of the vdW sum (0.70 next to a hydrogen bond, which is itself exempt) are chemistry and are dropped; if none is left GFN-FF is used."""
    from pyscf import gto, dft, lib
    lib.num_threads(1)
    path = os.path.join(RES, f"dim2_{a}_{b}.partial.json")
    d = json.load(open(path)) if os.path.exists(path) else {}
    if "geom" not in d:
        for lvl in ("--gfn 2", "--gfnff"):
            rng = np.random.default_rng(11); mon = {}
            for k in {a, b}:
                E, syms, X, m = h.opt_single(DMOL[k], os.path.join(wd, f"m_{k}{lvl[-1]}"), nconf=3, gfn=lvl); mon[k] = (E, syms, X - X.mean(0))
            (EA, SA, XA), (EB, SB, XB) = mon[a], mon[b]; n = len(SA); got = []
            for k in range(40):
                Y = XB @ h.rot(rng).T; u = rng.normal(size=3); u /= np.linalg.norm(u); r = 0.0
                while np.min(np.linalg.norm(XA[:, None] - (Y + r * u)[None], axis=2)) < 2.6: r += 0.1
                w = os.path.join(wd, f"d{k}{lvl[-1]}"); os.makedirs(w, exist_ok=True)
                open(os.path.join(w, "s.xyz"), "w").write(h.xyz(SA + SB, np.vstack([XA, Y + r * u])))
                E = h.run_xtb(w, f"s.xyz {lvl} --opt tight")
                if E is None or not os.path.exists(os.path.join(w, "xtbopt.xyz")): continue
                Z = h.read_xyz_frames(os.path.join(w, "xtbopt.xyz"), n + len(SB))[0]
                q = np.min(np.linalg.norm(Z[:n, None] - Z[None, n:], axis=2) / np.array([[VDW[x] + VDW[y] for y in SB] for x in SA]))
                Dm = np.linalg.norm(Z[:n, None] - Z[None, n:], axis=2)      # H bonds are allowed: H...N/O under 2.6 A
                hb = np.array([[("H" in (x, y)) and bool({x, y} & {"N", "O"}) for y in SB] for x in SA]) & (Dm > 1.6)
                q = np.min(np.where(hb, 9.0, Dm / np.array([[VDW[x] + VDW[y] for y in SB] for x in SA])))
                if q >= (0.70 if hb.any() and (Dm[hb] < 2.6).any() else 0.80): got.append((E - EA - EB, Z.tolist(), float(q)))
            if got: break
        got.sort(key=lambda g: g[0])
        d = dict(syms=SA + SB, nA=n, geom=got[0][1], eps_start=-got[0][0], level=lvl, contact=got[0][2], n_ok=len(got), e={}); h.save(path, d)
    mx = int(os.environ.get("PYSCF_MAX_MEMORY", "3000")); nA = d["nA"]; X0 = np.array(d["geom"]); ns = len(X0)
    u = X0[nA:].mean(0) - X0[:nA].mean(0); u /= np.linalg.norm(u)
    def sp(tag, X, ghost):
        if tag in d["e"]: return d["e"][tag]
        mol = gto.M(atom=[(("ghost-" + s) if ghost(i) else s, p) for i, (s, p) in enumerate(zip(d["syms"], X))], basis="def2-tzvp", verbose=0, max_memory=mx)
        mf = dft.RKS(mol, xc="wb97m-v").density_fit(); mf.nlcgrids.level = 1; mf.conv_tol = 1e-9; mf.max_cycle = 200
        e = mf.kernel()
        if not mf.converged: raise RuntimeError(f"SCF {tag} not converged")
        d["e"][tag] = e; h.save(path, d); return e
    def eps(s):
        X = X0.copy(); X[nA:] += s * u; t = f"{s:.2f}"
        return -(sp(t + "AB", X, lambda i: False) - sp(t + "A", X, lambda i: i >= nA) - sp(t + "B", X, lambda i: i < nA)) * h.HART
    v = {s: eps(s) for s in (0.0, 0.3)}
    step = 0.3 if v[0.3] > v[0.0] else -0.3
    s = 0.3 if step > 0 else 0.0
    while abs(s + step) < 1.6:                       # walk uphill until eps drops, then fit a parabola through the top three
        s = round(s + step, 2); v[s] = eps(s)
        if v[s] < v[round(s - step, 2)]: break
    top = max(v, key=v.get); near = sorted(v, key=lambda x: abs(x - top))[:3]
    c = np.polyfit(near, [v[x] for x in near], 2); best = c[2] - c[1] ** 2 / (4 * c[0]) if c[0] < 0 else v[top]
    return dict(a=a, b=b, eps_dft_kJ=float(max(best, v[top])), scan={str(k): x for k, x in v.items()}, eps_start_kJ=d["eps_start"], level=d["level"],
                contact=d["contact"], n_ok=d["n_ok"], syms=d["syms"], nA=nA, geom=d["geom"])
