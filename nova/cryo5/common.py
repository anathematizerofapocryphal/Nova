"""Workstream 5 shared definitions: solutes, solvents, xtb helpers, cluster builder."""
import os, sys, json, subprocess, numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.append(os.path.join(HERE, "..", "foldscreen"))
from foldscreen import build  # noqa: E402
XTB = "/tmp/claude-0/s/494505667444/scratchpad/tools/xtb-dist/bin/xtb"
HART = 2625.4996           # kJ/mol per Eh
RES = os.path.join(HERE, "res"); WORK = os.path.join(HERE, "work")
NA = 6.02214076e23

# calibrants for cohesive energy: SMILES, exp Hildebrand delta (MPa^0.5, 298 K), exp molar volume (cm3/mol)
CALIB = {"hexane": ("CCCCCC", 14.9, 131.6), "cyclohexane": ("C1CCCCC1", 16.8, 108.7),
         "benzene": ("c1ccccc1", 18.8, 89.4), "toluene": ("Cc1ccccc1", 18.2, 106.8),
         "acetone": ("CC(C)=O", 20.0, 74.0), "acetonitrile": ("CC#N", 24.4, 52.6),
         "pyridine": ("c1ccncc1", 21.8, 80.9), "methanol": ("CO", 29.6, 40.7), "ethanol": ("CCO", 26.5, 58.5),
         "dmso": ("CS(C)=O", 26.7, 71.3), "tep": ("CCOP(=O)(OCC)OCC", 22.3, 171.0),
         "ccl4": ("ClC(Cl)(Cl)Cl", 17.8, 97.1), "etoac": ("CCOC(C)=O", 18.1, 98.5), "cs2": ("S=C=S", 20.5, 60.0)}
LETTERS = {"L_a_isobutane": "CC(C)C", "L_p_acetonitrile": "CC#N", "L_b_4Me-imidazole": "Cc1c[nH]cn1",
           "L_s_methanethiol": "CS"}
FAMS = ["phosphoramidate", "aminoborane", "phosphazene", "thiazyl_phos", "mixPA_BN_one"]


# polymer check of the delta route (coordinator request 15 Dec): methyl-capped 4-mers, same cluster protocol.
# delta_exp = high-polymer value (MPa^0.5), range in brackets
POLY = {
    "PE": ("CCCCCCCCCC", 16.5, (15.8, 17.1)),
    "PDMS": ("C[Si](C)(C)O[Si](C)(C)O[Si](C)(C)O[Si](C)(C)C", 15.0, (14.9, 15.6)),
    "PMMA": ("CC(C)(C(=O)OC)CC(C)(C(=O)OC)CC(C)(C(=O)OC)CC(C)(C)C(=O)OC", 19.0, (18.6, 19.4)),
    "nylon6": ("CC(=O)NCCCCCC(=O)NCCCCCC(=O)NCCCCCC(=O)NCCCCCC(=O)NC", 25.0, (22.0, 28.0)),
}


# apolar backbones for a cold-liquid cell (coordinator request 15 Dec): methyl-capped 4-mers, one cold-liquid letter
# per residue in the order CH2SMe, CH2CN, 2-furyl, isobutyl
_R = ["CSC", "CC#N", "c1ccco1", "CC(C)C"]
APOLAR = {
    "A1_siloxane": "C" + "".join(f"[Si](C)({r})O" for r in _R) + "C",
    "A2_carbosilane": "C" + "".join(f"[Si](C)({r})C" for r in _R) + "C",
    "A3_silane": "C" + "".join(f"[Si](C)({r})" for r in _R) + "C",
    "A4_vinyl": "C" + "".join(f"CC({r})" for r in _R) + "C",
    "A5_phosphazene_nBu": "C" + "".join(f"P(CCCC)({r})=N" for r in _R) + "C",
    "A6_phosphinoborane": "C" + "".join(f"[P+](C)({r})[BH2-]" for r in _R) + "C",
}


def solute_smiles(name):
    """names: calibrant key, letter key, 'mono:<fam>' (seq 'a'), 'tet:<fam>' (seq 'apbs'), 'oct:<fam>:<seq>'"""
    if name in CALIB: return CALIB[name][0]
    if name in LETTERS: return LETTERS[name]
    if name.startswith("poly:"): return POLY[name[5:]][0]
    if name.startswith("apo:"): return APOLAR[name[4:]]
    if name.startswith("eng:"): from eng import ENG; return ENG[name[4:]]
    if name.startswith("ref:"): from eng import REFS; return REFS[name[4:]][0]
    kind, fam = name.split(":")[:2]
    seq = {"mono": "a", "tet": "apbs"}.get(kind) or name.split(":")[2]
    return build(fam, seq)[2]


# explicit solvents for MD: T (K), liquid density (g/cm3), components [(smiles, count)]
SOLV_MD = {"N2": (77, 0.808, [("N#N", 150)]), "CH4": (111, 0.423, [("C", 60)]), "C2H6": (184, 0.545, [("CC", 38)]),
           "CO2": (250, 1.046, [("O=C=O", 100)]), "S8": (400, 1.79, [("S1SSSSSSS1", 37)]),
           "LiKNO3": (420, 1.90, [("[Li+]", 26), ("[K+]", 34), ("[O-][N+](=O)[O-]", 60)]),   # eutectic, mp ~398 K
           "NH3": (240, 0.681, [("N", 75)])}                                                # control
# SMD descriptors [n, n(298), alpha, beta, gamma(cal/mol/A2 = 1.4393*sigma mN/m), eps, phi, psi], at working T
SMD = {"N2_77K": [1.198, 1.198, 0, 0, 12.90, 1.433, 0, 0], "CH4_111K": [1.29, 1.29, 0, 0, 18.78, 1.676, 0, 0],
       "C2H6_184K": [1.33, 1.33, 0, 0, 23.43, 1.77, 0, 0], "CO2_250K": [1.27, 1.27, 0, 0.10, 13.0, 1.61, 0, 0],
       "S8_400K": [1.87, 1.87, 0, 0, 86.4, 3.5, 0, 0], "NH3_240K": [1.325, 1.325, 0.14, 0.62, 49.05, 22.4, 0, 0]}


def embed(smi, nconf=1, seed=7):
    m = Chem.AddHs(Chem.MolFromSmiles(smi))
    p = AllChem.ETKDGv3(); p.randomSeed = seed
    cids = list(AllChem.EmbedMultipleConfs(m, nconf, p))
    if not cids:
        p.useRandomCoords = True; cids = list(AllChem.EmbedMultipleConfs(m, nconf, p))
    return m, [m.GetConformer(c).GetPositions() for c in cids]


def xyz(syms, X, title=""):
    return f"{len(syms)}\n{title}\n" + "".join(f"{s} {x:.5f} {y:.5f} {z:.5f}\n" for s, (x, y, z) in zip(syms, X))


def read_xyz_frames(path, n):
    L = open(path).read().split("\n"); fr = []; i = 0
    while i + n + 2 <= len(L) and L[i].strip():
        fr.append(np.array([[float(v) for v in l.split()[1:4]] for l in L[i + 2:i + 2 + n]])); i += n + 2
    return fr


def run_xtb(wd, args, inp=None, chrg=0, fresh=True, restart_from=None):
    os.makedirs(wd, exist_ok=True)
    if fresh:
        for f in ("gfnff_topo", "gfnff_charges", "gfnff_adjacency", "xtbopt.xyz", "NOT_CONVERGED", "xtb.trj",
                  "mdrestart", "xtbmdok"):
            try: os.remove(os.path.join(wd, f))
            except FileNotFoundError: pass
    if restart_from:                     # MD continuation: xtb reads coordinates + velocities from ./mdrestart
        import shutil; shutil.copy(restart_from, os.path.join(wd, "mdrestart"))
    if inp: open(os.path.join(wd, "x.inp"), "w").write(inp)
    env = dict(os.environ, OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_STACKSIZE="1G")
    cmd = f"ulimit -s unlimited; {XTB} {args} --chrg {chrg}" + (" --input x.inp" if inp else "") + " > out.log 2>&1"
    subprocess.run(cmd, shell=True, cwd=wd, env=env)
    E = None
    for line in open(os.path.join(wd, "out.log"), errors="ignore"):
        if "TOTAL ENERGY" in line: E = float(line.split()[3]) * HART
    return E


def opt_single(smi, wd, nconf=8, gfn="--gfnff"):
    """lowest of nconf ETKDG conformers after optimisation (gas). Returns E (kJ/mol), syms, X"""
    m, confs = embed(smi, nconf)
    syms = [a.GetSymbol() for a in m.GetAtoms()]; best = (None, None)
    for k, X in enumerate(confs):
        w = os.path.join(wd, f"c{k}"); open(os.path.join(os.makedirs(w, exist_ok=True) or w, "s.xyz"), "w").write(xyz(syms, X))
        E = run_xtb(w, f"s.xyz {gfn} --opt", chrg=Chem.GetFormalCharge(m))
        if E is not None and os.path.exists(os.path.join(w, "xtbopt.xyz")) and not os.path.exists(os.path.join(w, "NOT_CONVERGED")):
            if best[0] is None or E < best[0]: best = (E, read_xyz_frames(os.path.join(w, "xtbopt.xyz"), len(syms))[0])
    return best[0], syms, best[1], m


def rot(rng):
    q = rng.normal(size=4); q /= np.linalg.norm(q); a, b, c, d = q
    return np.array([[a*a+b*b-c*c-d*d, 2*(b*c-a*d), 2*(b*d+a*c)], [2*(b*c+a*d), a*a-b*b+c*c-d*d, 2*(c*d-a*b)],
                     [2*(b*d-a*c), 2*(c*d+a*b), a*a-b*b-c*c+d*d]])


def pack(pieces, R, rng, center_first=False, dheavy=3.0, dH=2.2, tries=20000):
    """pieces: list of (syms, X). Random rigid placement inside sphere R with minimum intermolecular distances
    (kept large so GFN-FF never perceives an intermolecular bond). Returns syms, X, owner index per atom."""
    S, P, own = [], np.zeros((0, 3)), []; H = np.zeros(0, bool)
    for k, (sy, X) in enumerate(pieces):
        X = X - X.mean(0); h = np.array([s == "H" for s in sy])
        for t in range(tries):
            Y = X @ rot(rng).T + (0 if (center_first and k == 0) else rng.uniform(-R, R, 3))
            if np.linalg.norm(Y, axis=1).max() > R and not (center_first and k == 0): continue
            if len(P):
                D = np.linalg.norm(Y[:, None] - P[None], axis=2)
                lim = np.where(h[:, None] | H[None], dH, dheavy)
                if (D < lim).any(): continue
            break
        else:
            raise RuntimeError(f"pack failed at piece {k} (R={R:.1f})")
        S += sy; P = np.vstack([P, Y]); own += [k] * len(sy); H = np.concatenate([H, h])
    return S, P, np.array(own)


def mass(syms):
    pt = Chem.GetPeriodicTable(); return sum(pt.GetAtomicWeight(s) for s in syms)


def vdw_volume(m, X):
    """molecular vdW volume (A^3) on a grid, from the given geometry"""
    m = Chem.Mol(m); c = m.GetConformer()
    for i, p in enumerate(X): c.SetAtomPosition(i, p.tolist())
    return AllChem.ComputeMolVolume(m, confId=c.GetId(), gridSpacing=0.2)


def resume_opt(wd, name):
    """checkpoint for xtb optimisations: xtb appends every step to xtbopt.log; if a previous run was
    interrupted, restart from its last geometry instead of the original start"""
    log, out = os.path.join(wd, "xtbopt.log"), os.path.join(wd, "xtbopt.xyz")
    if os.path.exists(log) and not os.path.exists(out):
        n = int(open(os.path.join(wd, name)).readline())
        fr = read_xyz_frames(log, n)
        if fr:
            S = [l.split()[0] for l in open(os.path.join(wd, name)).read().split("\n")[2:2 + n]]
            open(os.path.join(wd, name), "w").write(xyz(S, fr[-1]))
    if os.path.exists(log): os.remove(log)


def save(path, d):
    os.makedirs(os.path.dirname(path), exist_ok=True); tmp = path + ".tmp"
    json.dump(d, open(tmp, "w"), indent=1); os.replace(tmp, path)
