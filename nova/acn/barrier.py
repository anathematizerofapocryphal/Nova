"""Barriers for nucleophilic additions in liquid NH3: direct (NH3) vs amidine-carried routes of the autocatalytic cores.

Workflow per reaction:
  1. Reactant complex = nucleophile + electrophile (+ optional NH3 proton shuttle), RDKit embed, xTB opt (ALPB none).
  2. Product complex built by editing bonds on the SAME atom ordering (RDKit RWMol), embedded, xTB opt.
  3. xTB reaction path (xtb --path, RMSD-push) between them; highest point = TS guess; xTB Hessian there.
  4. B3LYP-D3BJ/def2-TZVP gas + IEF-PCM(NH3, B3LYP/def2-SVP) single points on reactant complex, TS and the
     separated reactants (from the solvolysis cache).
  dG_act (1 M) = G(TS) - sum G(separated reactants), with xTB RRHO at 240 K for every species.
  Also reported: dE_act from the reactant complex (intrinsic barrier, no association cost).
Usage: python barrier.py [workers]   -> barriers/<name>.json
"""
import json, os, re, subprocess, sys, math, time
import numpy as np
from concurrent.futures import ProcessPoolExecutor, as_completed
from rdkit import Chem
from rdkit.Chem import AllChem
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "solvolysis"))

XTB = "/tmp/claude-0/s/494505667444/scratchpad/tools/xtb-dist/bin/xtb"
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "barriers"); os.makedirs(OUT, exist_ok=True)
WRK = os.path.join(HERE, "work_ts"); os.makedirs(WRK, exist_ok=True)
H2KJ, R, T = 2625.4996, 8.314462618e-3, 240.0
EPS_NH3 = 22.4

# name: (nucleophile SMILES, electrophile SMILES, kind, shuttle)
#  kind 'nitrile': Nu-H + R-C#N -> R-C(=NH)-Nu ; kind 'yne': Nu-H + HC#C-CN -> Nu-CH=CH-CN
REACTIONS = {
    "NH3+HCN":              ("N", "C#N", "nitrile", 0),
    "NH3+HCN_shuttle":      ("N", "C#N", "nitrile", 1),
    "formamidine+HCN":      ("N=CN", "C#N", "nitrile", 0),
    "formamidine+HCN_shuttle": ("N=CN", "C#N", "nitrile", 1),
    "NH3+cyanamide":        ("N", "N#CN", "nitrile", 0),
    "NH3+cyanamide_shuttle": ("N", "N#CN", "nitrile", 1),
    "formamidine+cyanamide_shuttle": ("N=CN", "N#CN", "nitrile", 1),
    "NH3+cyanoacetylene":   ("N", "C#CC#N", "yne", 0),
    "NH3+cyanoacetylene_shuttle": ("N", "C#CC#N", "yne", 1),
    "formamidine+cyanoacetylene_shuttle": ("N=CN", "C#CC#N", "yne", 1),
    "aminoacrylonitrile_imine+NH3_shuttle": ("N", "N#CCC=N", "nitrile", 1),
    # cationic relays (general-acid catalysis): NH4+ = the solvated proton in NH3; amidinium = product catalysis
    "NH3+HCN_NH4":             ("N", "C#N", "nitrile", 2),
    "formamidine+HCN_NH4":     ("N=CN", "C#N", "nitrile", 2),
    "NH3+HCN_formamidinium":   ("N", "C#N", "nitrile", 3),
    "NH3+cyanamide_NH4":       ("N", "N#CN", "nitrile", 2),
    "NH3+cyanamide_guanidinium": ("N", "N#CN", "nitrile", 4),
    "NH3+cyanoacetylene_NH4":  ("N", "C#CC#N", "yne", 2),
    "NH3+HCN_amidine": ("N", "C#N", "nitrile", 5),
    "NH3+cyanamide_amidine": ("N", "NC#N", "nitrile", 5),
    # ammonolysis of nova backbone links (14 Dec): NH3 attacks X, leaving N takes a proton via an NH3 relay or NH4+
    "amm_BN2_shuttle": ("N", "C[NH2+][BH2-][NH+](C)[BH3-]", "subst:[BH2-:1][NH+:2]([CH3])[BH3-]", 1),
    "amm_PA1_shuttle": ("N", "CP(=O)(OC)NC", "subst:[P:1][N:2]C", 1),
    "amm_PN1_shuttle": ("N", "CP(C)(C)=NP(C)(C)=NC", "subst:[P:1](=NC)[N:2]=P", 1),
    "amm_SA1_shuttle": ("N", "CNS(=O)(=O)NC", "subst:[S:1][N:2]C", 1),
    "amm_BN2_NH4": ("N", "C[NH2+][BH2-][NH+](C)[BH3-]", "subst:[BH2-:1][NH+:2]([CH3])[BH3-]", 2),
    "amm_PA1_NH4": ("N", "CP(=O)(OC)NC", "subst:[P:1][N:2]C", 2),
    "amm_PN1_NH4": ("N", "CP(C)(C)=NP(C)(C)=NC", "subst:[P:1](=NC)[N:2]=P", 2),
    "amm_SA1_NH4": ("N", "CNS(=O)(=O)NC", "subst:[S:1][N:2]C", 2),
    # 22 Dec: NH3 attacks the O-alkyl CARBON from behind (ion-pair product, no proton moved); a chain splitting with no NH3
    "amm_PA_SN2": ("N", "CP(=O)(OC)NC", "sn2:[CH3:1][O:2]P", 0),
    "amm_PAchain_SN2": ("N", "CP(C)(=O)OCNP(C)(C)=O", "sn2:[CH2:1]([N])[O:2]P", 0),
    # charged backbone (runs on ws0-anion): neutral triester, bare diester anion, diester with NH4+ beside it as a spectator
    "sn2C_triester_neutral": ("N", "COP(=O)(OC)OC", "sn2:[CH3:1][O:2]P", 0),
    "sn2C_diester_anion": ("N", "COP(=O)([O-])OC", "sn2:[CH3:1][O:2]P", 0),
    "sn2C_diester_NH4pair": ("N", "COP(=O)([O-])OC", "sn2:[CH3:1][O:2]P", 2),
    # acid route to PN1 in two steps: the chain takes the proton first (bridging N), then NH3 attacks P opposite the leaving N
    "amm_PN1H_SN2": ("N", "C[P+](C)(C)NP(C)(C)=NC", "sn2:[P:1](=NC)[NH:2][P+]", 0),
    "amm_PN1H_base": ("N", "C[P+](C)(C)NP(C)(C)=NC", "sn2:[P:1](=NC)[NH:2][P+]", 1),
    # chain protonated where the proton is most stable (the N on the other side of the attacked P); NH3 attacks, a second NH3 relays
    "amm_PN1Hplus_shuttle": ("N", "CP(C)(C)=N[P+](C)(C)NC", "subst:[P+:1]([NH]C)[N:2]=P", 1),
    # 22 Dec: the leaving N has no lone pair until B-N breaks, so NH3 pushes it off from behind first and the proton moves later
    "amm_BN2_SN2": ("N", "C[NH2+][BH2-][NH+](C)[BH3-]", "sn2:[BH2-:1]([NH2+])[NH+:2]([CH3])[BH3-]", 0),
    "amm_BN2_SN2base": ("N", "C[NH2+][BH2-][NH+](C)[BH3-]", "sn2:[BH2-:1]([NH2+])[NH+:2]([CH3])[BH3-]", 1),
    # acid route to PA1 in two steps: NH4+ protonates the bridging N first (a separate dG), then NH3 attacks P in line with it
    "amm_PA1H_SN2": ("N", "CP(=O)(OC)[NH2+]C", "sn2:[P:1][NH2+:2]C", 0),
    "amm_PA1H_SN2base": ("N", "CP(=O)(OC)[NH2+]C", "sn2:[P:1][NH2+:2]C", 1),
    "amm_SA1H_SN2": ("N", "CNS(=O)(=O)[NH2+]C", "sn2:[S:1][NH2+:2]C", 0),
    "amm_BN2_SN2_NH4": ("N", "C[NH2+][BH2-][NH+](C)[BH3-]", "sn2:[BH2-:1]([NH2+])[NH+:2]([CH3])[BH3-]", 2),
    # NH4+ meets a B-H: H2 leaves and NH3 takes the hydride's place on that B (middle BH2, not the BH3 end, which a chain does not have)
    "BN2_H2_NH4": ("[NH4+]", "C[NH2+][BH2-][NH+](C)[BH3-]", "h2:[BH2-:1]", 0),
    # real sulfamide chain is N-S(O2)-N-CH(R)-N: the carbon sits between two N, which the small SA1 model leaves out
    "amm_SAchain_SN2": ("N", "CS(=O)(=O)NCNS(=O)(=O)C", "sn2:[CH2:1]([NH])[NH:2]S", 0),
    # the same chain falling apart with no NH3 at all: the P=O oxygen takes the N-H proton while the C-O bond breaks (six-ring)
    "PAchain_self": (None, "CP(C)(=O)OCNP(C)(C)=O", "ret:[O:3]=P[O:2][CH2:1][NH:4]P", 0),
    "SAchain_self": (None, "CS(=O)(=O)NCNS(=O)(=O)C", "ret:[O:3]=S[NH:2][CH2:1][NH:4]S", 0),   # same idea, S=O takes the proton
    # calibration: same six-ring split in the N-acyloxymethyl amide family, whose half-lives in water ARE measured (Bundgaard & Rasmussen 1991)
    "cal_acyloxy_self": (None, "CC(=O)OCNC(C)=O", "ret:[O:3]=C(C)[O:2][CH2:1][NH:4]C", 0),
    # base route of the SA1 chain, second step: the chain that has lost an N-H proton throws out the other sulfonamide
    "SAchain_anion": (None, "CS(=O)(=O)[N-]CNS(=O)(=O)C", "frag:[N-:4][CH2:1][NH:2]S", 0),
    # BN2 base route on a 3-unit chain: a mid-chain N that has lost its proton pushes out the next unit (a real cut)
    "BN3_anion": (None, "C[NH2+][BH2-][N](C)[BH2-][NH+](C)[BH3-]", "frag:[N;X3;+0:4][BH2-:1][NH+:2](C)[BH3-]", 0),
    # possible fix for PA: two carbons between O and N, so the attacked carbon has no N on it
    "amm_PAC2_SN2": ("N", "CP(C)(=O)OCCNP(C)(C)=O", "sn2:[CH2:1]([CH2])[O:2]P", 0),
    # the fix's own weak point: its N curls round and pushes the O off (three-ring), no NH3 needed
    "PAC2_ring3": (None, "CP(C)(=O)OCCNP(C)(C)=O", "cyc:[NH:3][CH2][CH2:1][O:2]", 0),
    "PAC2_ring5": (None, "CP(C)(=O)OCCNP(C)(C)=O", "cyc:[O:3]=P[NH][CH2][CH2:1][O:2]", 0),   # same, but the P=O oxygen attacks (five-ring)
    # base route of the PA fix: the N that has lost its proton closes the three-ring and pushes the O off
    "PAC2_anion_ring3": (None, "CP(C)(=O)OCC[N-]P(C)(C)=O", "cyc:[N-:3][CH2][CH2:1][O:2]", 0),
    # possible fix for SA1: two carbons between the N atoms; NH3 attack, and the deprotonated N closing a three-ring
    "amm_SAC2_SN2": ("N", "CS(=O)(=O)NCCNS(=O)(=O)C", "sn2:[CH2:1]([CH2])[NH:2]S", 0),
    "SAC2_anion_ring3": (None, "CS(=O)(=O)NCC[N-]S(=O)(=O)C", "cyc:[N-:3][CH2][CH2:1][NH:2]", 0),
    # elimination, only possible with two carbons in the link: NH3 takes an H from the carbon next to N while the leaving group goes
    "amm_PAC2_E2": ("N", "CP(C)(=O)OCCNP(C)(C)=O", "e2:[CH2:3][CH2:1][O:2]P", 0),
    "amm_SAC2_E2": ("N", "CS(=O)(=O)NCCNS(=O)(=O)C", "e2:[CH2:3][CH2:1][NH:2]S", 0),
    # base route: NH3 pulls the proton off the middle N while the neighbouring B-N bond opens (N=B forms, amine leaves)
    "amm_BN2_E2": ("N", "C[NH2+][BH2-][NH+](C)[BH3-]", "e2:[NH2+:2](C)[BH2-:1][NH+:3](C)[BH3-]", 0),
    "split_BN2": (None, "C[NH2+][BH2-][NH+](C)[BH3-]", "elim:[NH2+:3](C)[BH2-:1][NH+:2](C)[BH3-]", 0),
}


def env():
    return dict(os.environ, OMP_NUM_THREADS="1", OMP_STACKSIZE="1G")


SOLV = ""    # extra xTB flags, e.g. an implicit solvent for reactions that make an ion pair
CHARGE = 0   # total charge of the current system (set by ts_opt for cationic relays)
# atom pairs of the reactant that xTB would join by mistake (they are held apart during the scan): {name: SMARTS with :1 and :2}
APART = {"amm_PN1H_base": "[P+:1]NP=[N:2]", "amm_PN1H_SN2": "[P+:1]NP=[N:2]"}
SHUTTLE = {1: "N", 2: "[NH4+]", 3: "[NH2+]=CN", 4: "[NH2+]=C(N)N", 5: "N=CN"}   # 5 = neutral formamidine, bifunctional 8-ring relay   # relay: NH3, ammonium, formamidinium, guanidinium


def xtb(args, wd):
    if CHARGE:
        args += f" --chrg {CHARGE}"
    args += SOLV
    r = subprocess.run(["bash", "-c", "ulimit -s unlimited; " + XTB + " " + args], cwd=wd, capture_output=True,
                       text=True, env=env())
    return r.stdout


def write_xyz(path, syms, X, comment=""):
    with open(path, "w") as f:
        f.write(f"{len(syms)}\n{comment}\n" + "\n".join(f"{s} {x:.6f} {y:.6f} {z:.6f}" for s, (x, y, z) in zip(syms, X)) + "\n")


def read_xyz(path, frame=-1):
    L = open(path).read().strip().splitlines(); n = int(L[0]); frames = []
    i = 0
    while i < len(L):
        n = int(L[i]); blk = L[i + 2:i + 2 + n]
        frames.append(([b.split()[0] for b in blk], np.array([[float(v) for v in b.split()[1:4]] for b in blk]),
                       L[i + 1]))
        i += n + 2
    return frames if frame is None else frames[frame]


def build(nu, el, kind, shuttle):
    """Return reactant and product RDKit mols with identical atom ordering (explicit H)."""
    if kind.startswith("cyc:"):     # one molecule: its N (:3) attacks C (:1), L (:2) leaves; ring closes
        rmol = Chem.AddHs(Chem.MolFromSmiles(el)); patt = Chem.MolFromSmarts(kind[4:]); mp = {q.GetAtomMapNum(): q.GetIdx() for q in patt.GetAtoms() if q.GetAtomMapNum()}
        m = rmol.GetSubstructMatches(patt)[0]; X, L_, D_ = m[mp[1]], m[mp[2]], m[mp[3]]; pr = Chem.RWMol(rmol); pr.RemoveBond(X, L_); pr.AddBond(D_, X, Chem.BondType.SINGLE)
        return rmol, pr.GetMol(), (D_, X), [(D_, X, 1.50)], [(X, L_)]
    if kind.startswith("frag:"):    # one molecule: X (:1)-L (:2) breaks, N (:4) makes a double bond to X; no H moves
        rmol = Chem.AddHs(Chem.MolFromSmiles(el)); patt = Chem.MolFromSmarts(kind[5:]); mp = {q.GetAtomMapNum(): q.GetIdx() for q in patt.GetAtoms() if q.GetAtomMapNum()}
        m = rmol.GetSubstructMatches(patt)[0]; X, L_, N_ = (m[mp[k]] for k in (1, 2, 4)); pr = Chem.RWMol(rmol); pr.RemoveBond(X, L_)
        return rmol, pr.GetMol(), (N_, X), [(N_, X, 1.28)], [(X, L_)]
    if kind.startswith("ret:"):     # one molecule, six-ring: acceptor O (:3) takes H from N (:4), C (:1)-O (:2) breaks, C=N forms
        rmol = Chem.AddHs(Chem.MolFromSmiles(el)); patt = Chem.MolFromSmarts(kind[4:]); mp = {q.GetAtomMapNum(): q.GetIdx() for q in patt.GetAtoms() if q.GetAtomMapNum()}
        m = rmol.GetSubstructMatches(patt)[0]; X, L_, D_, N_ = (m[mp[k]] for k in (1, 2, 3, 4)); H_ = next(q.GetIdx() for q in rmol.GetAtomWithIdx(N_).GetNeighbors() if q.GetSymbol() == "H")
        pr = Chem.RWMol(rmol); pr.RemoveBond(X, L_); pr.RemoveBond(N_, H_); pr.AddBond(D_, H_, Chem.BondType.SINGLE)
        return rmol, pr.GetMol(), (D_, H_), [(D_, H_, 1.00)], [(X, L_), (N_, H_)]
    if kind.startswith("elim:"):    # one molecule splits: X-L breaks while H moves from the N on X (:3) to L (:2)
        rmol = Chem.AddHs(Chem.MolFromSmiles(el)); patt = Chem.MolFromSmarts(kind[5:])
        mp = {a.GetAtomMapNum(): a.GetIdx() for a in patt.GetAtoms() if a.GetAtomMapNum()}
        m = rmol.GetSubstructMatches(patt)[0]; X, L_, D_ = m[mp[1]], m[mp[2]], m[mp[3]]
        h = [n.GetIdx() for n in rmol.GetAtomWithIdx(D_).GetNeighbors() if n.GetSymbol() == "H"][0]
        pr = Chem.RWMol(rmol); pr.RemoveBond(X, L_); pr.RemoveBond(D_, h); pr.AddBond(h, L_, Chem.BondType.SINGLE)
        return rmol, pr.GetMol(), (h, L_), [(h, L_, 1.03)], [(D_, h), (X, L_)]
    if kind.startswith("e2:"):      # Nu + H-N(:3)-X(:1)-L(:2) -> Nu-H(+) + N=X + L
        a = Chem.AddHs(Chem.MolFromSmiles(nu)); b = Chem.AddHs(Chem.MolFromSmiles(el)); rmol = Chem.CombineMols(a, b); n0 = a.GetNumAtoms(); Chem.SanitizeMol(rmol)
        patt = Chem.MolFromSmarts(kind[3:]); mp = {q.GetAtomMapNum(): q.GetIdx() for q in patt.GetAtoms() if q.GetAtomMapNum()}; m = b.GetSubstructMatches(patt)[0]; X, L_, D_ = (n0 + m[mp[i]] for i in (1, 2, 3))
        h = [n.GetIdx() for n in rmol.GetAtomWithIdx(D_).GetNeighbors() if n.GetSymbol() == "H"][0]; pr = Chem.RWMol(rmol); pr.RemoveBond(D_, h); pr.RemoveBond(X, L_); pr.AddBond(0, h, Chem.BondType.SINGLE)
        return rmol, pr.GetMol(), (0, h), [(0, h, 1.04)], [(D_, h), (X, L_)]
    if kind.startswith("h2:"):      # N-H(+) + H-B -> H2 + N-B
        a = Chem.AddHs(Chem.MolFromSmiles(nu)); b = Chem.AddHs(Chem.MolFromSmiles(el)); rmol = Chem.CombineMols(a, b); n0 = a.GetNumAtoms(); Chem.SanitizeMol(rmol)
        X = n0 + b.GetSubstructMatches(Chem.MolFromSmarts(kind[3:]))[0][0]; hy = lambda i: [n.GetIdx() for n in rmol.GetAtomWithIdx(i).GetNeighbors() if n.GetSymbol() == "H"][0]
        hN, hB = hy(0), hy(X); pr = Chem.RWMol(rmol); pr.RemoveBond(0, hN); pr.RemoveBond(X, hB); pr.AddBond(hN, hB, Chem.BondType.SINGLE); pr.AddBond(0, X, Chem.BondType.SINGLE)
        return rmol, pr.GetMol(), (hN, hB), [(hN, hB, 0.76), (0, X, 1.62)], [(0, hN), (X, hB)]
    parts = [Chem.AddHs(Chem.MolFromSmiles(nu)), Chem.AddHs(Chem.MolFromSmiles(el))]
    if shuttle:
        parts.append(Chem.AddHs(Chem.MolFromSmiles(SHUTTLE[shuttle])))
    rmol = parts[0]
    for p in parts[1:]:
        rmol = Chem.CombineMols(rmol, p)
    n0, n1 = parts[0].GetNumAtoms(), parts[1].GetNumAtoms()
    # nucleophile N: an sp3-like N with H (amine N) in part 0
    nuN = [a.GetIdx() for a in rmol.GetAtoms() if a.GetIdx() < n0 and a.GetSymbol() == "N" and a.GetTotalNumHs(includeNeighbors=True) > 0
           and all(b.GetBondType() == Chem.BondType.SINGLE for b in a.GetBonds())][0]
    nuH = [n.GetIdx() for n in rmol.GetAtomWithIdx(nuN).GetNeighbors() if n.GetSymbol() == "H"][0]
    pr = Chem.RWMol(rmol)
    if kind.startswith("sn2:"):      # Nu + C-L -> Nu(+)-C + L(-), backside; the proton moves later, not in this step
        patt = Chem.MolFromSmarts(kind[4:]); mp = {a.GetAtomMapNum(): a.GetIdx() for a in patt.GetAtoms() if a.GetAtomMapNum()}
        m = [m for m in rmol.GetSubstructMatches(patt) if n0 <= m[0] < n0 + n1][0]; eC, L = m[mp[1]], m[mp[2]]
        pr.RemoveBond(eC, L); pr.AddBond(nuN, eC, Chem.BondType.SINGLE)
        if shuttle == 1:               # a second NH3 acts as the base: it takes the attacker's spare proton
            sN = n0 + n1; pr.RemoveBond(nuN, nuH); pr.AddBond(nuH, sN, Chem.BondType.SINGLE)
            return rmol, pr.GetMol(), (nuN, eC), [(nuN, eC, 1.68), (nuH, sN, 1.04)], [(eC, L), (nuN, nuH)]
        return rmol, pr.GetMol(), (nuN, eC), [(nuN, eC, {"C": 1.50, "B": 1.62}.get(rmol.GetAtomWithIdx(eC).GetSymbol(), 1.75))], [(eC, L)]
    if kind.startswith("subst:"):   # Nu-H + X-L -> Nu-X + H-L (ammonolysis of a backbone link); SMARTS maps :1 = X, :2 = L
        patt = Chem.MolFromSmarts(kind[6:])
        mp = {a.GetAtomMapNum(): a.GetIdx() for a in patt.GetAtoms() if a.GetAtomMapNum()}
        m = [m for m in rmol.GetSubstructMatches(patt) if n0 <= m[0] < n0 + n1][0]
        eC, L = m[mp[1]], m[mp[2]]
        pr.RemoveBond(eC, L); pr.AddBond(nuN, eC, Chem.BondType.SINGLE)
        acceptor = L
        pr.RemoveBond(nuN, nuH)
        dXN = {"B": 1.60, "P": 1.68, "S": 1.66}.get(rmol.GetAtomWithIdx(eC).GetSymbol(), 1.6)
        form = [(nuN, eC, dXN)]; brk = [(nuN, nuH), (eC, L)]
        if shuttle:
            sN = n0 + n1
            sH = [n.GetIdx() for n in rmol.GetAtomWithIdx(sN).GetNeighbors() if n.GetSymbol() == "H"][0]
            pr.AddBond(nuH, sN, Chem.BondType.SINGLE); pr.RemoveBond(sN, sH); pr.AddBond(sH, acceptor, Chem.BondType.SINGLE)
            form += [(nuH, sN, 1.02), (sH, acceptor, 1.03)]; brk += [(sN, sH)]
        else:
            pr.AddBond(nuH, acceptor, Chem.BondType.SINGLE); form += [(nuH, acceptor, 1.03)]
        pm = pr.GetMol()
        for a in pm.GetAtoms():
            a.SetNoImplicit(True)
        pm.UpdatePropertyCache(strict=False)
        return rmol, pm, (nuN, eC), form, brk
    if kind == "nitrile":
        patt = Chem.MolFromSmarts("[C]#[N]")
        cands = [m for m in rmol.GetSubstructMatches(patt) if n0 <= m[0] < n0 + n1]
        # pick the nitrile carbon NOT attached to an amino N if possible (cyanamide: the C#N carbon is unique anyway)
        eC, eN = cands[0]
        pr.GetBondBetweenAtoms(eC, eN).SetBondType(Chem.BondType.DOUBLE)
        pr.AddBond(nuN, eC, Chem.BondType.SINGLE)
        acceptor = eN
    else:  # terminal alkyne conjugated to nitrile: Nu adds to terminal C, H goes to the internal C
        patt = Chem.MolFromSmarts("[CH1]#[C]-C#N")
        m = [m for m in rmol.GetSubstructMatches(patt) if n0 <= m[0] < n0 + n1][0]
        eC, eC2 = m[0], m[1]
        pr.GetBondBetweenAtoms(eC, eC2).SetBondType(Chem.BondType.DOUBLE)
        pr.AddBond(nuN, eC, Chem.BondType.SINGLE)
        acceptor = eC2
    pr.RemoveBond(nuN, nuH)
    form = [(nuN, eC, 1.42)]; brk = [(nuN, nuH)]
    if shuttle == 5:   # amidine relay: Nu-H -> imine N, amino N-H -> acceptor, C=N shifts
        sNi, sC, sNa = n0 + n1, n0 + n1 + 1, n0 + n1 + 2
        sH = [n.GetIdx() for n in rmol.GetAtomWithIdx(sNa).GetNeighbors() if n.GetSymbol() == "H"][0]
        pr.AddBond(nuH, sNi, Chem.BondType.SINGLE)
        pr.GetBondBetweenAtoms(sNi, sC).SetBondType(Chem.BondType.SINGLE)
        pr.GetBondBetweenAtoms(sC, sNa).SetBondType(Chem.BondType.DOUBLE)
        pr.RemoveBond(sNa, sH); pr.AddBond(sH, acceptor, Chem.BondType.SINGLE)
        form += [(nuH, sNi, 1.02), (sH, acceptor, 1.05)]; brk += [(sNa, sH)]
    elif shuttle:
        sN = n0 + n1
        sH = [n.GetIdx() for n in rmol.GetAtomWithIdx(sN).GetNeighbors() if n.GetSymbol() == "H"][0]
        pr.AddBond(nuH, sN, Chem.BondType.SINGLE)      # Nu-H proton goes to the shuttle
        pr.RemoveBond(sN, sH); pr.AddBond(sH, acceptor, Chem.BondType.SINGLE)  # shuttle proton to the acceptor
        form += [(nuH, sN, 1.02), (sH, acceptor, 1.05)]; brk += [(sN, sH)]
    else:
        pr.AddBond(nuH, acceptor, Chem.BondType.SINGLE)
        form += [(nuH, acceptor, 1.05)]
    pm = pr.GetMol()
    for a in pm.GetAtoms():
        a.SetNoImplicit(True)
    Chem.SanitizeMol(pm)
    return rmol, pm, (nuN, eC), form, brk


def embed(m, seed):
    """Embed each fragment on its own, then place fragments 3.5 A apart along random directions (no overlaps)."""
    m = Chem.Mol(m)
    frags = Chem.GetMolFrags(m, asMols=False)
    X = np.zeros((m.GetNumAtoms(), 3)); rng = np.random.default_rng(seed)
    centre = np.zeros(3)
    for fi, idxs in enumerate(frags):
        sub = Chem.RWMol(Chem.PathToSubmol(m, [b.GetIdx() for b in m.GetBonds()
                                                if b.GetBeginAtomIdx() in idxs], atomMap={})) if len(idxs) > 1 else None
        fm = Chem.Mol(m)
        em = Chem.RWMol(fm)
        for i in sorted(set(range(m.GetNumAtoms())) - set(idxs), reverse=True):
            em.RemoveAtom(i)
        em = em.GetMol(); Chem.SanitizeMol(em)
        if em.GetNumAtoms() > 1:
            if AllChem.EmbedMolecule(em, randomSeed=seed + fi) != 0:
                AllChem.EmbedMolecule(em, randomSeed=seed + fi, useRandomCoords=True)
            (AllChem.MMFFOptimizeMolecule(em) if AllChem.MMFFHasAllMoleculeParams(em) else AllChem.UFFOptimizeMolecule(em))
            Y = np.array(em.GetConformer().GetPositions())
        else:
            Y = np.zeros((1, 3))
        Y -= Y.mean(0)
        if fi > 0:
            u = rng.normal(size=3); u /= np.linalg.norm(u)
            Y += centre + u * (3.5 + 0.5 * fi)
        for k, i in enumerate(sorted(idxs)):
            X[i] = Y[k]
    return [a.GetSymbol() for a in m.GetAtoms()], X


def dft_points(syms, X, eps):
    from pyscf import gto, dft, lib
    from pyscf.dispersion import dftd3
    lib.num_threads(1)
    at = "\n".join(f"{s} {x} {y} {z}" for s, (x, y, z) in zip(syms, X))
    def scf(basis, e=None):
        mol = gto.M(atom=at, basis=basis, charge=CHARGE, verbose=0)
        mf = dft.RKS(mol).density_fit(); mf.xc = "b3lyp"; mf.conv_tol = 1e-9
        if e:
            mf = mf.PCM(); mf.with_solvent.method = "IEF-PCM"; mf.with_solvent.eps = e
        return float(mf.kernel())
    etz = scf("def2-tzvp"); esvp = scf("def2-svp"); epcm = scf("def2-svp", eps)
    ed = float(dftd3.DFTD3Dispersion(gto.M(atom=at, basis="sto-3g", charge=CHARGE, verbose=0), xc="b3lyp", version="d3bj")
               .get_dispersion()["energy"])
    return dict(E_tz=etz, E_d3=ed, dG_pcm=epcm - esvp)


def g_rrho(wd, xyzname, tag):
    open(os.path.join(wd, "t.inp"), "w").write("$thermo\n   temp=240.00\n$end\n")
    out = xtb(f"{xyzname} --hess --input t.inp --namespace {tag}", wd)
    G = None
    for line in out.splitlines():
        p = line.split()
        if len(p) >= 5 and p[0] == "240.00":
            G = float(p[4])
    nimag = len(re.findall(r"imag", out))
    freqs = re.findall(r"eigval :\s+(.*)", out)
    return G, out


def task(name):
    out = os.path.join(OUT, name + ".json")
    if os.path.exists(out):
        return name + " cached"
    t0 = time.time()
    nu, el, kind, sh = REACTIONS[name]
    wd = os.path.join(WRK, name); os.makedirs(wd, exist_ok=True)
    rmol, pmol, (a, b), form, brk = build(nu, el, kind, sh)
    # reactant complex: embed fragments, put nucleophile N ~3.0 A from electrophile C
    syms, X = embed(rmol, 3)
    # pull the two reacting atoms to 2.9 A with a constrained xTB opt, then free opt
    write_xyz(os.path.join(wd, "r0.xyz"), syms, X)
    open(os.path.join(wd, "c.inp"), "w").write(f"$constrain\n force constant=0.5\n distance: {a+1}, {b+1}, 2.9\n$end\n$opt\n engine=lbfgs\n$end\n")
    xtb("r0.xyz --opt --input c.inp --namespace rc", wd)
    open(os.path.join(wd, "lb.inp"), "w").write("$opt\n engine=lbfgs\n$end\n")
    xtb("rc.xtbopt.xyz --opt tight --input lb.inp --namespace r", wd)
    syms_r, Xr, _ = read_xyz(os.path.join(wd, "r.xtbopt.xyz"))
    # product complex: same ordering
    # product from the reactant geometry: pull formed bonds in, push broken bonds out, then relax freely
    cons = "".join(f" distance: {i+1}, {j+1}, {d}\n" for i, j, d in form) + \
           "".join(f" distance: {i+1}, {j+1}, 2.6\n" for i, j in brk)
    open(os.path.join(wd, "pc.inp"), "w").write("$constrain\n force constant=1.0\n" + cons + "$end\n$opt\n engine=lbfgs\n$end\n")
    xtb("r.xtbopt.xyz --opt --input pc.inp --namespace pc", wd)
    xtb("pc.xtbopt.xyz --opt tight --input lb.inp --namespace p", wd)
    syms_p = read_xyz(os.path.join(wd, "p.xtbopt.xyz"))[0]
    assert syms_p == syms_r
    # relaxed multi-coordinate scan: every changed bond interpolated from reactant to product distance
    _, Xp_, _ = read_xyz(os.path.join(wd, "p.xtbopt.xyz"))
    pairs = [(i, j) for i, j, _ in form] + list(brk)
    d_r = [float(np.linalg.norm(Xr[i] - Xr[j])) for i, j in pairs]
    d_p = [float(np.linalg.norm(Xp_[i] - Xp_[j])) for i, j in pairs]
    NST = 16
    prev = "r.xtbopt.xyz"; scan = []
    for k in range(NST + 1):
        f = k / NST
        cons = "".join(f" distance: {i+1}, {j+1}, {dr + f*(dp-dr):.4f}\n" for (i, j), dr, dp in zip(pairs, d_r, d_p))
        open(os.path.join(wd, f"s{k}.inp"), "w").write("$constrain\n force constant=2.0\n" + cons +
                                                     "$end\n$opt\n engine=lbfgs\n$end\n")
        o = xtb(f"{prev} --opt --input s{k}.inp --namespace s{k}", wd)
        prev = f"s{k}.xtbopt.xyz"
        if not os.path.exists(os.path.join(wd, prev)):
            json.dump({"name": name, "error": f"scan step {k} failed"}, open(out, "w")); return name + " scan failed"
        e = float(open(os.path.join(wd, prev)).read().splitlines()[1].split()[1])
        scan.append(e)
    kmax = int(np.argmax(scan))
    # DFT (with PCM) on the points around the xTB maximum; the highest DFT point is the TS estimate
    best = None
    for k in range(max(1, kmax - 2), min(NST, kmax + 2) + 1):
        sy, Xk, _ = read_xyz(os.path.join(wd, f"s{k}.xtbopt.xyz"))
        d = dft_points(sy, Xk, EPS_NH3)
        Ek = d["E_tz"] + d["E_d3"] + d["dG_pcm"]
        if best is None or Ek > best[0]:
            best = (Ek, k, d, sy, Xk)
    _, kts, ts, syms_t, Xt = best
    write_xyz(os.path.join(wd, "ts_guess.xyz"), syms_t, Xt)
    m = [(max(scan) - scan[0]) / 4.184 * H2KJ / H2KJ * 627.5095]  # xTB scan barrier, kcal/mol
    dEx = [(scan[-1] - scan[0]) * 627.5095]
    Gt, hout = g_rrho(wd, "ts_guess.xyz", "tsh")
    Gr, _ = g_rrho(wd, "r.xtbopt.xyz", "rh")
    nimag_ts = len(re.findall(r"significant imaginary", hout))
    rc = dft_points(syms_r, Xr, EPS_NH3)
    # separated reactants from the solvolysis cache (same level of theory, 1 M)
    import analyze
    from run import run_xtb, load
    from dftqueue import task_gas, task_pcm, gas_path, pcm_path
    seps = [nu, el] + (["N"] * sh)
    Gsep = 0.0
    for s in seps:
        try:
            load(s)["G_rrho"]
        except Exception:
            run_xtb(s)
        if not os.path.exists(gas_path(s)):
            task_gas(s)
        if not os.path.exists(pcm_path(s, "NH3")):
            task_pcm(s, "NH3")
        Gsep += analyze.G_solvent("NH3") if s == "N" else analyze.G_solute(s, "NH3")
    corr1M = R * T * math.log(0.0831446 * T)
    G_ts = (ts["E_tz"] + ts["E_d3"] + ts["dG_pcm"] + Gt) * H2KJ + corr1M
    G_rc = (rc["E_tz"] + rc["E_d3"] + rc["dG_pcm"] + Gr) * H2KJ + corr1M
    res = dict(name=name, kind=kind, shuttle=sh, xtb_barrier_kcal=(max(scan) - scan[0]) * 627.5095, scan_kcal=[(e - scan[0]) * 627.5095 for e in scan], ts_step=kts,
               xtb_reaction_kcal=dEx[0], nimag_ts=nimag_ts,
               dG_act_from_separated=G_ts - Gsep, dG_act_from_complex=G_ts - G_rc,
               dE_act_complex=((ts["E_tz"] + ts["E_d3"] + ts["dG_pcm"]) - (rc["E_tz"] + rc["E_d3"] + rc["dG_pcm"])) * H2KJ,
               sec=time.time() - t0)
    json.dump(res, open(out, "w"), indent=1)
    return f"{name}: dG_act(sep, 1 M) {res['dG_act_from_separated']:.0f}, from complex {res['dG_act_from_complex']:.0f} kJ/mol ({res['sec']:.0f}s)"


if __name__ == "__main__":
    nw = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    names = [n for n in (sys.argv[2:] or REACTIONS)]
    with ProcessPoolExecutor(nw) as ex:
        futs = {ex.submit(task, n): n for n in names}
        for f in as_completed(futs):
            try:
                print(f.result(), flush=True)
            except Exception as e:
                print("FAILED", futs[f], repr(e), flush=True)
    print("ALLDONE", flush=True)
