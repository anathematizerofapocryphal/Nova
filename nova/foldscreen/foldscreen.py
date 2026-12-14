"""Foldscreen: how much does sequence control 3D structure in a candidate 'nova protein' backbone?

For a backbone family F and an alphabet of side-group letters, random sequences of length N are built,
each is searched for its lowest-energy fold (basin hopping: random torsion kicks + GFN-FF optimisation with
ALPB implicit solvent), and the folds are compared:
  - compactness (radius of gyration of backbone atoms, relative to the extended chain)
  - fold identity: backbone contact map (atoms of residues i, j with |i-j| >= 3 closer than RC)
  - stability gap: energy of the lowest minimum whose contact map differs (Jaccard distance > 0.5) from the
    global minimum, minus the global-minimum energy (kJ/mol)
  - expressivity: number of distinct folds among the sequences, and mean pairwise contact-map distance
A protein-like family has compact folds, sizeable gaps, and folds that change with sequence.
Usage: python foldscreen.py FAMILY NSEQ LEN SEED [SOLVENT]
"""
import json, os, sys, time, subprocess, itertools
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms as MT

XTB = "/tmp/claude-0/s/494505667444/scratchpad/tools/xtb-dist/bin/xtb"
HERE = os.path.dirname(os.path.abspath(__file__))
HART = 2625.4996
RC = 6.0
NBH = int(os.environ.get("FS_NBH", "150"))

# side-group letters (attached through their first atom)
LET = {"a": "CC(C)C",          # apolar: isobutyl
       "p": "CC#N",            # polar aprotic: cyanomethyl
       "b": "Cc1c[nH]cn1",     # basic / metal ligand: imidazolylmethyl
       "s": "CS"}              # thiol: mercaptomethyl (soft metal ligand)

# backbone families: residue SMILES with [*:1] = side group position; backbone atoms carry map numbers 7..9
# (used to find backbone atoms); residues are written head-to-tail.
FAM = {
    "peptide":   lambda R: f"[NH:7][CH:8]({R})[C:9](=O)",                 # reference only
    "peptoid":   lambda R: f"[N:7]({R})[CH2:8][C:9](=O)",
    "amidine":   lambda R: f"[NH:7][CH2:8][C:9](=N{R})",                  # -NH-CH2-C(=NR)- poly(amidine)
    "urea":      lambda R: f"[NH:7][CH:8]({R})[NH:9]C(=O)",               # aminal-urea: -NH-CHR-NH-CO-
    "aminoborane": lambda R: f"[NH+:7]({R})[BH2-:8]",                    # -[NHR-BH2]- polyaminoborane (N+/B- dative)
    "phosphazene": lambda R: f"[N:7]=[P:8](C)({R})",                      # -[N=P(Me)R]-
    "silazane":  lambda R: f"[NH:7][Si:8](C)({R})",                       # -[NH-SiMeR]-
    "isocyanide": lambda R: f"[C:7](=N{R})",                              # poly(isocyanide), rigid helix
    # --- inorganic / hybrid backbones ---
    "siloxane":  lambda R: f"[O:7][Si:8](C)({R})",                        # -[O-SiMeR]- (very flexible)
    "silane":    lambda R: f"[Si:7](C)({R})",                             # -[SiMeR]- sigma-conjugated
    "germane":   lambda R: f"[Ge:7](C)({R})",                             # -[GeMeR]-
    "carbosilane": lambda R: f"[Si:7](C)({R})[CH2:8]",                    # -[SiMeR-CH2]-
    "aminoalane": lambda R: f"[NH+:7]({R})[AlH2-:8]",                     # -[NHR-AlH2]- (dative N->Al)
    "phosphonate": lambda R: f"[O:7][P:8](=O)({R})[O:9]CC",               # -[O-P(O)R-O-CH2CH2]- polyphosphonate
    "boronate":  lambda R: f"[O:7][B:8]({R})[O:9]CC",                     # -[O-BR-O-CH2CH2]- Lewis-acidic backbone
    # --- longer, mixed repeats (user, 9 Dec 22:30: repeat units can have many atoms; peptide = 3 chain atoms,
    #     6 counting O and H). Each has 4 chain atoms mixing a stiff link and a swivel, like the amide + C-alpha.
    "phosphoramidate": lambda R: f"[NH:7][P:8](=O)({R})[O:9]C",          # -NH-P(O)R-O-CH2-
    "sulfamide":  lambda R: f"[NH:7]S(=O)(=O)[NH:8][CH:9]({R})",         # -NH-SO2-NH-CHR-
    "borosiloxane": lambda R: f"[O:7][Si:8](C)({R})[O:9]B(C)",           # -O-SiMeR-O-BMe- (B Lewis acid)
    "phosphazane_borane": lambda R: f"[N:7]=[P:8](C)({R})[NH2+:9][BH2-]", # -N=PMeR-NH2-BH2- (all inorganic)
    "aminoborane_C2": lambda R: f"[NH+:7]({R})[BH2-:8][CH2:9]C",          # -NHR-BH2-CH2-CH2-
    "thiazyl_phos": lambda R: f"[N:7]=[S:8](=O)(C)[N:9]=P(C)({R})",       # -N=S(O)Me-N=PMeR- (S-N-P, all inorganic)
    # --- other organic controls ---
    "vinyl":     lambda R: f"[CH2:7][CH:8]({R})",                         # atactic vinyl polymer
    "ester":     lambda R: f"[O:7][CH:8]({R})[C:9](=O)",                  # polyester (depsipeptide-like)
    "thioether": lambda R: f"[S:7][CH:8]({R})[CH2:9]",                    # -[S-CHR-CH2]-
}
ENDS = {"peptide": ("C", "C"), "peptoid": ("C", "C"), "amidine": ("C", "C"), "urea": ("C", "C"),
        "aminoborane": ("C", "C"), "phosphazene": ("C", "C"), "silazane": ("C[Si](C)(C)", "C"),
        "isocyanide": ("C", "C"), "siloxane": ("C[Si](C)(C)", "C"), "silane": ("C", "C"), "germane": ("C", "C"),
        "carbosilane": ("C", "C"), "aminoalane": ("C", "C"), "phosphonate": ("C", "C"), "boronate": ("C", "C"),
        "phosphoramidate": ("C", "C"), "sulfamide": ("C", "C"), "borosiloxane": ("C[Si](C)(C)", "C"),
        "phosphazane_borane": ("C", "C"), "aminoborane_C2": ("C", "C"), "thiazyl_phos": ("C", "C"),
        "vinyl": ("C", "C"), "ester": ("C", "C"), "thioether": ("C", "C")}
IONS = os.environ.get("FS_IONS", "")   # e.g. "Zn+2:2" adds two free Zn2+ ions (metal cross-links)
T_POP = (240.0, 300.0)


def _close_ring(m):
    """join the atoms bonded to the two dummy atoms [*:5] (head) and [*:6] (tail), then delete the dummies"""
    rw = Chem.RWMol(m)
    d5 = [a.GetIdx() for a in rw.GetAtoms() if a.GetAtomicNum() == 0 and a.GetAtomMapNum() == 5][0]
    d6 = [a.GetIdx() for a in rw.GetAtoms() if a.GetAtomicNum() == 0 and a.GetAtomMapNum() == 6][0]
    n5 = rw.GetAtomWithIdx(d5).GetNeighbors()[0].GetIdx(); n6 = rw.GetAtomWithIdx(d6).GetNeighbors()[0].GetIdx()
    bt = rw.GetBondBetweenAtoms(d6, n6).GetBondType()
    rw.AddBond(n5, n6, bt)
    for d in sorted((d5, d6), reverse=True): rw.RemoveAtom(d)
    m = rw.GetMol(); Chem.SanitizeMol(m); return m


# coordination chains: metal nodes IN the backbone; the letters are the BRIDGING ligands, so the sequence is a
# sequence of M-L-M angles and bridge lengths (imidazolate ~140 deg, thiolate ~100-110, cyanide ~180,
# carboxylate syn-anti). Each node: Zn2+ + NH3 + Cl- + bridge(-1) -> neutral residue. Map 7 = metal, 8 = bridge donor.
BRIDGE = {"i": "[n-:8]1ccn(c1)",      # imidazolate (N,N')
          "s": "[S-:8](C)",           # methanethiolate (mu-S)
          "c": "[C-:8]#N",            # cyanide (C,N)
          "o": "[O-:8]C(C)=O"}        # acetate (syn-anti O,O')
COORD = {"coordZn": ("Zn", "Cl"), "coordCu": ("Cu", None)}


# Mixed backbones (10 Dec): a firm frame (A) with a site-rich B-N stretch (B); mask gives the unit type per position.
MIX = {"mixPA_BN_ends": ("phosphoramidate", "aminoborane", "AABBBBAA"),
       "mixPA_BN_alt": ("phosphoramidate", "aminoborane", "ABABABAB"),
       "mixPN_BN_ends": ("phosphazene", "aminoborane", "AABBBBAA"),
       "mixPN_BN_alt": ("phosphazene", "aminoborane", "ABABABAB"),
       "mixPA_BN_caps": ("phosphoramidate", "aminoborane", "ABBBBBBA"),   # 04:40: fewer frame units
       "mixPA_BN_one": ("phosphoramidate", "aminoborane", "BBBABBBB"),
       "mixPA_BN_one1": ("phosphoramidate", "aminoborane", "BABBBBBB"),   # 05:35: where the one frame unit sits
       "mixPA_BN_one5": ("phosphoramidate", "aminoborane", "BBBBBABB"),
       "mixPN_BN_one": ("phosphazene", "aminoborane", "BBBABBBB")}


def build_coord(fam, seq):
    M, cap = COORD[fam]
    if M == "Zn": node = lambda: "[Zn+:7](<-N)(Cl)"   # Zn(II): +1 formal here, the covalent bridge-out is X-
    else: node = lambda: "[Cu+:7]"     # linear Cu(I): bridge-in, bridge-out (each residue charge 0)
    smi = "N->" + "".join(node() + BRIDGE[x] + "->" for x in seq)
    smi += "[Zn](<-N)(Cl)Cl" if M == "Zn" else "[Cu+]<-N"
    return smi


def build(fam, seq):
    """fam: a FAM key, or 'cyclo_<FAM>' (head-to-tail ring), or 'star3_<FAM>' (three arms on a tetrahedral
    Si core carrying a methyl; the sequence is split evenly between the arms, arm residues numbered consecutively
    with a gap of 3 between arms so that same-arm neighbours never count as contacts across arms)"""
    if fam in COORD:
        smi = build_coord(fam, seq); m = Chem.MolFromSmiles(smi)
    elif fam.startswith("cyclo_"):
        base = fam[6:]
        smi = "[*:5]" + "".join(FAM[base](LET[x]) for x in seq) + "[*:6]"
        m = Chem.MolFromSmiles(smi)
        if m is None: raise ValueError(f"bad SMILES {smi}")
        m = _close_ring(m)
    elif fam.startswith("pieces"):
        # 'pieces2_<FAM>': the same letters cut into K separate chains (no backbone between them); with FS_IONS the
        # pieces can only be held together by metal ions / packing. Residues numbered with a gap of 3 between pieces.
        K = int(fam[6]); base = fam[8:]; k = len(seq) // K
        head, tail = ENDS[base]
        smi = ".".join(head + "".join(FAM[base](LET[x]) for x in seq[i * k:(i + 1) * k]) + tail for i in range(K))
        m = Chem.MolFromSmiles(smi)
    elif fam.startswith("star3_"):
        base = fam[6:]; k = len(seq) // 3
        arms = [seq[:k], seq[k:2 * k], seq[2 * k:]]
        tail = ENDS[base][1]
        smi = "C[Si]" + "".join("(" + "".join(FAM[base](LET[x]) for x in a) + tail + ")" for a in arms[:2]) \
              + "".join(FAM[base](LET[x]) for x in arms[2]) + tail
        m = Chem.MolFromSmiles(smi)
        if m is None: raise ValueError(f"bad SMILES {smi}")
    elif fam in MIX:
        A, B, mask = MIX[fam]
        smi = ENDS[A if mask[0] == "A" else B][0] + "".join(FAM[A if mask[i % len(mask)] == "A" else B](LET[x])
                                                             for i, x in enumerate(seq)) + ENDS[A if mask[-1] == "A" else B][1]
        m = Chem.MolFromSmiles(smi)
    else:
        head, tail = ENDS[fam]
        smi = head + "".join(FAM[fam](LET[x]) for x in seq) + tail
        m = Chem.MolFromSmiles(smi)
    if m is None:
        raise ValueError(f"bad SMILES {smi}")
    bb = []  # backbone atoms in order, grouped by residue
    res = -1
    for a in m.GetAtoms():
        if a.GetAtomMapNum() == 7: res += 1
        if a.GetAtomMapNum() in (7, 8, 9):
            r = res + 3 * (res // max(1, len(seq) // 3)) if fam.startswith("star3_") else \
                res + 3 * (res // max(1, len(seq) // int(fam[6]))) if fam.startswith("pieces") else res
            bb.append((r, a.GetIdx()))
        a.SetAtomMapNum(0)
    m = Chem.AddHs(m)
    smi = Chem.MolToSmiles(Chem.RemoveHs(m))
    if IONS:   # "Zn+2:2" or "Zn+2:2:2" (= two Zn2+, each with two explicit NH3 caps standing in for the solvent)
        parts = IONS.split(":"); sym, n = parts[0], int(parts[1]); ncap = int(parts[2]) if len(parts) > 2 else 0
        for _ in range(n):
            m = Chem.CombineMols(m, Chem.MolFromSmiles(f"[{sym}]"))
            for _ in range(ncap): m = Chem.CombineMols(m, Chem.AddHs(Chem.MolFromSmiles("N")))
    return m, bb, smi


def donors(m):
    """ligand atoms an ion can sit on: aromatic N without H, nitrile N, S, carbonyl/phosphoryl O"""
    out = []
    for a in m.GetAtoms():
        z = a.GetSymbol()
        if z == "N" and a.GetTotalNumHs() == 0 and (a.GetIsAromatic() or a.GetDegree() == 1): out.append(a.GetIdx())
        elif z == "S": out.append(a.GetIdx())
        elif z == "O" and a.GetDegree() == 1: out.append(a.GetIdx())
    return out


def chain_frags(m):
    """atom index sets of the oligomer pieces (fragments with more than 8 atoms; ions and NH3 caps excluded)"""
    return [list(f) for f in Chem.GetMolFrags(m) if len(f) > 8]


def _rot(rng):
    q = rng.normal(size=4); q /= np.linalg.norm(q); a, b, c, d = q
    return np.array([[a*a+b*b-c*c-d*d, 2*(b*c-a*d), 2*(b*d+a*c)], [2*(b*c+a*d), a*a-b*b+c*c-d*d, 2*(c*d-a*b)],
                     [2*(b*d-a*c), 2*(c*d+a*b), a*a-b*b-c*c+d*d]])


def _clash_free(Y, f, placed, dmin=2.4):
    if not placed: return True
    P = Y[placed]; Q = Y[f]
    return float(np.min(np.linalg.norm(P[:, None, :] - Q[None, :, :], axis=2))) > dmin


def gather(m, X, rng):
    """put every piece, randomly rotated, close together but without atom clashes (embedding leaves fragments
    far apart): each piece is tried at growing distance from the centre until no atom is within 2.4 A"""
    X = X.copy(); placed = []
    for f in chain_frags(m):
        c = X[f].mean(0); base = X[f] - c
        for t in range(200):
            v = rng.normal(size=3); v *= (3.0 + 0.05 * t) / np.linalg.norm(v)
            X[f] = base @ _rot(rng).T + v
            if _clash_free(X, f, placed): break
        placed += f
    return X


def rigid_kick(m, X, rng):
    """move one piece: random rotation, re-centred 4-10 A from the centroid of the other pieces, clash-free"""
    F = chain_frags(m)
    if len(F) < 2: return X
    i = rng.integers(len(F)); f = F[i]
    others = [a for j, g in enumerate(F) if j != i for a in g]
    cen = X[others].mean(0); base = X[f] - X[f].mean(0)
    for t in range(100):
        Y = X.copy(); v = rng.normal(size=3); v *= (4.0 + 0.06 * t) / np.linalg.norm(v)
        Y[f] = base @ _rot(rng).T + cen + v
        if _clash_free(Y, f, others): return Y
    return X


def place_ions(m, X, rng):
    ions = [a.GetIdx() for a in m.GetAtoms() if a.GetDegree() == 0 and a.GetSymbol() not in ("H",)]
    D = donors(m)
    if not ions or not D: return X
    X = X.copy()
    caps = [a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() == "N" and a.GetDegree() == 3
            and all(n.GetSymbol() == "H" for n in a.GetNeighbors())]          # free NH3 molecules
    per = len(caps) // len(ions) if ions else 0
    for j, k in enumerate(ions):
        d = D[rng.integers(len(D))]
        v = rng.normal(size=3); v /= np.linalg.norm(v)
        X[k] = X[d] + 2.2 * v
        for c in caps[j * per:(j + 1) * per]:       # move each cap (N and its 3 H) next to its ion
            w = rng.normal(size=3); w /= np.linalg.norm(w)
            hs = [n.GetIdx() for n in m.GetAtomWithIdx(c).GetNeighbors()]
            shift = X[k] + 2.1 * w - X[c]
            X[c] += shift; X[hs] += shift
    return X


def xyz_block(m, X):
    return f"{m.GetNumAtoms()}\n\n" + "".join(f"{a.GetSymbol()} {x:.5f} {y:.5f} {z:.5f}\n" for a, (x, y, z) in zip(m.GetAtoms(), X))


def clear_topo(wd):
    """GFN-FF caches its bond topology in gfnff_topo (and charges in gfnff_charges) and REUSES them for every later
    run in the same directory. A topology built from a bad geometry then tears atoms off in every later run (root
    cause found 10 Dec 02:45). Cleared at the start of each sequence (the first, validated start rebuilds it, and
    it then stays fixed = the intended molecule), and before every run when free ions can change their partners."""
    for f in ("gfnff_topo", "gfnff_charges", "gfnff_adjacency"):
        try: os.remove(os.path.join(wd, f))
        except FileNotFoundError: pass


def xtb_opt(m, X, wd, solv):
    os.makedirs(wd, exist_ok=True)
    if IONS: clear_topo(wd)
    open(os.path.join(wd, "s.xyz"), "w").write(xyz_block(m, X))
    for stale in ("xtbopt.xyz", "NOT_CONVERGED", "xtblast.xyz"):   # never read a previous run's geometry
        try: os.remove(os.path.join(wd, stale))
        except FileNotFoundError: pass
    env = dict(os.environ, OMP_NUM_THREADS="1", OMP_STACKSIZE="1G")
    chg = Chem.GetFormalCharge(m)
    out = subprocess.run(f"ulimit -s unlimited; {XTB} s.xyz --gfnff --opt --alpb {solv} --chrg {chg}", shell=True,
                         cwd=wd, env=env, capture_output=True, text=True).stdout
    if os.path.exists(os.path.join(wd, "NOT_CONVERGED")):
        return None, X                       # unconverged optimisation: discard (bug fixed 10 Dec 00:45)
    E = None
    for line in out.splitlines():
        if "TOTAL ENERGY" in line: E = float(line.split()[3])
    try:
        L = open(os.path.join(wd, "xtbopt.xyz")).read().split("\n")[2:2 + m.GetNumAtoms()]
        Y = np.array([[float(v) for v in l.split()[1:4]] for l in L])
    except Exception:
        return None, X
    return (None if E is None else E * HART), Y


_PT = Chem.GetPeriodicTable()


def topo_ok(m, Y):
    """True if the optimised geometry still has the intended bonds (no bond longer than 1.3 x the covalent-radius
    sum, 1.5 x for dative/metal bonds) and no new bond between heavy atoms (closer than 0.85 x). Torsion kicks can
    overlap atoms; GFN-FF then builds its topology from the bad geometry and atoms can be torn off (found
    10 Dec 01:00 in urea, phosphonate, phosphoramidate). Such minima are discarded."""
    rc = [_PT.GetRcovalent(a.GetAtomicNum()) for a in m.GetAtoms()]
    bonded = set()
    for bd in m.GetBonds():
        i, j = bd.GetBeginAtomIdx(), bd.GetEndAtomIdx(); bonded.add((min(i, j), max(i, j)))
        metal = {m.GetAtomWithIdx(i).GetSymbol(), m.GetAtomWithIdx(j).GetSymbol()} & {"Zn", "Cu", "Al"}
        tol = 1.5 if bd.GetBondType() == Chem.BondType.DATIVE or metal else 1.3
        if np.linalg.norm(Y[i] - Y[j]) > tol * (rc[i] + rc[j]): return False
    heavy = [a.GetIdx() for a in m.GetAtoms() if a.GetAtomicNum() > 1]
    H = Y[heavy]; D = np.linalg.norm(H[:, None] - H[None], axis=2)
    R = np.array([rc[i] for i in heavy]); lim = 0.85 * (R[:, None] + R[None])
    for a, b in zip(*np.where(np.triu(D < lim, 1))):
        if (min(heavy[a], heavy[b]), max(heavy[a], heavy[b])) not in bonded: return False
    return True


def good_starts(m, seed, want=4):
    """Starting structures with intact bonds. Random-coordinate embedding can leave bonds stretched (urea N-H at
    1.41 A), and GFN-FF then omits that bond and the atom drifts off (root cause of the torn-off atoms, found
    10 Dec 01:40). Use standard ETKDG first, then random coordinates; clean up with UFF where parameters exist;
    keep only conformers that pass topo_ok."""
    keep = []
    for rc, n in ((False, 3 * want), (True, 3 * want)):
        m.RemoveAllConformers() if not keep else None
        trial = Chem.Mol(m); trial.RemoveAllConformers()
        ids = list(AllChem.EmbedMultipleConfs(trial, numConfs=n, randomSeed=seed + (1000 if rc else 0), useRandomCoords=rc))
        for c in ids:
            X = trial.GetConformer(c).GetPositions()
            if not topo_ok(m, X):
                try:
                    if AllChem.UFFHasAllMoleculeParams(trial):
                        AllChem.UFFOptimizeMolecule(trial, confId=c, maxIters=500); X = trial.GetConformer(c).GetPositions()
                except Exception: pass
            if topo_ok(m, X): keep.append(X)
            if len(keep) >= want: break
        if len(keep) >= want: break
    m.RemoveAllConformers()
    out = []
    for X in keep:
        conf = Chem.Conformer(m.GetNumAtoms())
        for k, p in enumerate(X): conf.SetAtomPosition(k, p.tolist())
        out.append(m.AddConformer(conf, assignId=True))
    return out


def torsions(m):
    out = []
    for b in m.GetBonds():
        if b.GetBondType() != Chem.BondType.SINGLE or b.IsInRing(): continue
        i, j = b.GetBeginAtom(), b.GetEndAtom()
        a = [n.GetIdx() for n in i.GetNeighbors() if n.GetIdx() != j.GetIdx() and n.GetSymbol() != "H"]
        d = [n.GetIdx() for n in j.GetNeighbors() if n.GetIdx() != i.GetIdx() and n.GetSymbol() != "H"]
        if a and d: out.append((a[0], i.GetIdx(), j.GetIdx(), d[0]))
    return out


def contacts(X, bb, nres, ring=False):
    """residue-level contact set: residues i, j (sequence separation >= 3; around the ring for cyclic
    oligomers) with any backbone atoms closer than RC"""
    C = set()
    for (ri, ai), (rj, aj) in itertools.combinations(bb, 2):
        sep = abs(ri - rj); sep = min(sep, nres - sep) if ring else sep
        if sep >= 3 and np.linalg.norm(X[ai] - X[aj]) < RC:
            C.add((min(ri, rj), max(ri, rj)))
    return frozenset(C)


def jacc(A, B):
    if not A and not B: return 0.0
    return 1 - len(A & B) / len(A | B)


def rg(X, idx):
    P = X[idx]; return float(np.sqrt(((P - P.mean(0)) ** 2).sum(1).mean()))


def search(fam, seq, seed, solv, wd):
    rng = np.random.default_rng(seed)
    m, bb, smi = build(fam, seq)
    nres = len(seq); ring = fam.startswith("cyclo_")
    os.makedirs(wd, exist_ok=True); clear_topo(wd); bbi = [i for _, i in bb]
    if fam in COORD:
        # RDKit cannot type Zn/Cu, so embed a surrogate with the same atom order (Zn -> tetrahedral Si,
        # Cu -> linear Be) and copy its coordinates; GFN-FF then sees the metal-ligand bonds as bonds
        rw = Chem.RWMol(m)
        for a in rw.GetAtoms():
            if a.GetSymbol() in ("Zn", "Cu"):
                a.SetAtomicNum(14 if a.GetSymbol() == "Zn" else 4); a.SetFormalCharge(0)
        for b in rw.GetBonds():
            if b.GetBondType() == Chem.BondType.DATIVE:
                b.SetBondType(Chem.BondType.SINGLE); d = b.GetBeginAtom(); d.SetFormalCharge(d.GetFormalCharge() + 1)
        sur = rw.GetMol(); sur.UpdatePropertyCache(strict=False); Chem.GetSymmSSSR(sur)
        cids = list(AllChem.EmbedMultipleConfs(sur, numConfs=4, randomSeed=seed, useRandomCoords=True))
        for c in cids: m.AddConformer(sur.GetConformer(c), assignId=True)
        cids = [cf.GetId() for cf in m.GetConformers()]
    else:
        cids = good_starts(m, seed)
    minima = []
    best = None
    for c in cids:
        X0 = m.GetConformer(c).GetPositions()
        if fam.startswith("pieces"): X0 = gather(m, X0, rng)
        if IONS: X0 = place_ions(m, X0, rng)
        E, Y = xtb_opt(m, X0, wd, solv)
        if E is None or not topo_ok(m, Y): continue
        minima.append((E, contacts(Y, bb, nres, ring), rg(Y, bbi)))
        if best is None or E < best[0]: best = (E, Y)
    if best is None:
        raise RuntimeError("no converged start")
    cur = best; tors = torsions(m)
    conf = m.GetConformer(cids[0])
    T_BH = 2.5 * 4.184
    for step in range(NBH):
        for k, p in enumerate(cur[1]): conf.SetAtomPosition(k, p.tolist())
        for t in rng.choice(len(tors), size=min(len(tors), rng.integers(1, 4)), replace=False):
            a, b, c, d = tors[t]
            try: MT.SetDihedralDeg(conf, a, b, c, d, MT.GetDihedralDeg(conf, a, b, c, d) + rng.uniform(-150, 150))
            except Exception: pass
        X0 = conf.GetPositions()
        if fam.startswith("pieces") and rng.random() < 0.4: X0 = rigid_kick(m, X0, rng)
        if IONS and rng.random() < 0.3: X0 = place_ions(m, X0, rng)
        E, Y = xtb_opt(m, X0, wd, solv)
        if E is None or not topo_ok(m, Y): continue
        minima.append((E, contacts(Y, bb, nres, ring), rg(Y, bbi)))
        if E < cur[0] or rng.random() < np.exp(-(E - cur[0]) / T_BH):
            cur = (E, Y)
        if E < best[0]: best = (E, Y)
    Cg = contacts(best[1], bb, nres, ring)
    alt = [E for E, C, r in minima if jacc(C, Cg) > 0.5]
    gap = (min(alt) - best[0]) if alt else None
    # extended reference Rg: all-anti embedding is not available generically; use max Rg seen
    rg_max = max(r for _, _, r in minima)
    uniq = {}
    for E, C, r in minima:          # dedupe revisited minima (same contacts, same energy to 0.2 kJ)
        uniq.setdefault((C, round(E / 0.2)), E)
    Eu = np.array(list(uniq.values())); Cu = [k[0] for k in uniq]
    infold = np.array([jacc(C, Cg) < 0.3 for C in Cu])
    pop = {}
    for T in T_POP:
        w = np.exp(-(Eu - Eu.min()) / (0.0083145 * T)); pop[str(int(T))] = float(w[infold].sum() / w.sum())
    return dict(seq=seq, smiles=smi, E=best[0], contacts=sorted(Cg), n_contacts=len(Cg), rg=rg(best[1], bbi),
                rg_max_seen=rg_max, gap_kJ=gap, n_minima=len(minima), n_unique=len(uniq), pop=pop, X=best[1].tolist(),
                low=sorted([[float(e - best[0]), sorted(c)] for (c, _), e in uniq.items() if e - best[0] < 20.0])[:40])


if __name__ == "__main__":
    fam, nseq, L, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    solv = sys.argv[5] if len(sys.argv) > 5 else "acetonitrile"
    alpha = os.environ.get("FS_ALPHA", "apbs")
    rep = int(os.environ.get("FS_REP", "0"))
    tag = (f"_{IONS.replace(':','x').replace('+','')}" if IONS else "") + (f"_r{rep}" if rep else "") + os.environ.get("FS_TAG", "")
    out = os.path.join(HERE, "res", f"{fam}_{solv}_L{L}_s{seed}{tag}.json"); os.makedirs(os.path.dirname(out), exist_ok=True)
    R = json.load(open(out)) if os.path.exists(out) else {}
    rng = np.random.default_rng(1000 + seed)
    seqs = ["".join(rng.choice(list(alpha), L)) for _ in range(nseq)]
    if os.environ.get("FS_SEQS"): seqs = os.environ["FS_SEQS"].split(",")  # explicit list (mutant scans)
    for q in seqs:
        if q in R: continue
        t0 = time.time()
        try:
            r = search(fam, q, seed + 7919 * rep, solv, os.path.join(HERE, "work", f"{fam}_{solv}_{q}{tag}"))
        except Exception as ex:
            print(f"{fam} {q}: FAILED {ex!r}", flush=True); continue
        r["sec"] = time.time() - t0; R[q] = r
        json.dump(R, open(out, "w"))
        print(f"{fam} {q}: E={r['E']:.1f} contacts={r['n_contacts']} rg={r['rg']:.2f}/{r['rg_max_seen']:.2f} "
              f"gap={r['gap_kJ'] if r['gap_kJ'] is None else round(r['gap_kJ'],1)} pop300={r['pop']['300']:.2f} "
              f"uniq={r['n_unique']} [{r['sec']:.0f}s]", flush=True)
    # family summary
    qs = list(R)
    D = [jacc(frozenset(map(tuple, R[a]["contacts"])), frozenset(map(tuple, R[b]["contacts"]))) for a, b in itertools.combinations(qs, 2)]
    folds = []
    for q in qs:
        C = frozenset(map(tuple, R[q]["contacts"]))
        if not any(jacc(C, F) < 0.3 for F in folds): folds.append(C)
    gaps = [R[q]["gap_kJ"] for q in qs if R[q]["gap_kJ"] is not None]
    pops = [R[q].get("pop", {}).get("300", np.nan) for q in qs]
    print(f"SUMMARY {fam} {solv}{tag} L={L}: median pop300={np.nanmedian(pops):.2f}", flush=True)
    print(f"SUMMARY {fam} {solv} L={L}: n={len(qs)} distinct folds={len(folds)} mean pair dist={np.mean(D) if D else 0:.2f} "
          f"mean contacts={np.mean([R[q]['n_contacts'] for q in qs]):.1f} median gap={np.median(gaps) if gaps else float('nan'):.1f} kJ/mol", flush=True)
    print("DONE", flush=True)
