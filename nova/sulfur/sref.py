"""S8 sulfurization reference reactions: GFN2-xTB ohess, ALPB(CS2) as S8 proxy, thermo at T."""
import os, sys, re, subprocess, json
from rdkit import Chem
from rdkit.Chem import AllChem
XTB = "/tmp/claude-0/s/494505667444/scratchpad/tools/xtb-dist/bin/xtb"
T = float(sys.argv[1]) if len(sys.argv) > 1 else 400.0
ROOT = os.path.dirname(os.path.abspath(__file__))
WORK = os.path.join(ROOT, f"calc_{int(T)}K")
HART = 2625.4996
MOLS = {
 "S8": "S1SSSSSSS1",
 "H2S": "S",
 "PMe3": "CP(C)C", "Me3PS": "CP(C)(C)=S",
 "P(OMe)3": "COP(OC)OC", "(MeO)3PS": "COP(=S)(OC)OC",
 "P(NMe2)3": "CN(C)P(N(C)C)N(C)C", "(Me2N)3PS": "CN(C)P(=S)(N(C)C)N(C)C",
 "H3B.NMe3": "[BH3-][N+](C)(C)C", "H2B(SH).NMe3": "S[BH2-][N+](C)(C)C",
 "H2B=NMe2": "B=N(C)C".replace("B=N","[BH2]=[N+]").replace("[N+](C)C","[N+](C)C") ,
 "HB(SH)NMe2": "SBN(C)C",
 "Me2NH": "CNC", "Me2NSSNMe2": "CN(C)SSN(C)C", "Me2NSNMe2": "CN(C)SN(C)C",
 "MeSSMe": "CSSC", "MeSSSMe": "CSSSC", "MeSSSSMe": "CSSSSC",
 "MeNH2": "CN", "MeN=S=S?": None,
}
MOLS["H2B=NMe2"] = "[BH2-]=[N+](C)C"
MOLS.update({  # round 2: S8 letter set, backbone links, S-S / P-S homolysis (radicals as (smiles, unpaired e))
 "Me3N": "CN(C)C", "Me3N-S": "C[N+](C)(C)[S-]",
 "Me2S": "CSC", "Me2S=S": "C[S+](C)[S-]", "MeSCN": "CSC#N", "MeSSCN": "CSSC#N",
 "Me3P=NMe": "CN=P(C)(C)C", "MeNSNMe": "C[N-][S+]=NC",
 "Me2P(O)NMe2": "CN(C)P(C)(C)=O", "Me2P(O)SNMe2": "CN(C)SP(C)(C)=O",
 "Me2P(O)NHMe": "CNP(C)(C)=O", "[Me2P(O)NMe]2S": "CN(SN(C)P(C)(C)=O)P(C)(C)=O",
 "MeS.": ("C[S]", 1), "MeSS.": ("CS[S]", 1), "MeSSS.": ("CSS[S]", 1), "MeS6Me": "CSSSSSSC",
 "S8chain": ("[S]SSSSSS[S]", 2),
 "Me2P(S)SMe": "CSP(C)(C)=S", "Me2P(S).": ("CP(C)=S".replace("P(C)=S", "[P](C)=S"), 1),
 "Me2BSMe": "CSB(C)C", "Me2B.": ("C[B]C", 1),
 # round 3 (coordinator 04:42): ionic amine route, amine + S8 -> ammonium polysulfide (cluster + ALPB continuum)
 "MeNH2": "CN", "Me3N+S8-": "C[N+](C)(C)SSSSSSS[S-]",
 "[Me2NH2+][Me2NS8-]": "C[NH2+]C.CN(C)SSSSSSS[S-]",
 "[MeNH3+][MeNHS8-]": "C[NH3+].CNSSSSSSS[S-]",
 "Me2NH.[Me2NH2+][Me2NS8-]": "CNC.C[NH2+]C.CN(C)SSSSSSS[S-]",
 "Me2NS8H": "CN(C)SSSSSSSS",
})
MOLS = {k: v for k, v in MOLS.items() if v}
RXNS = {  # name: (reactants{mol:coef}, products{mol:coef}); S8 in units of molecules
 "PMe3 -> Me3P=S":            ({"PMe3":1, "S8":1/8}, {"Me3PS":1}),
 "P(OMe)3 -> (MeO)3P=S":      ({"P(OMe)3":1, "S8":1/8}, {"(MeO)3PS":1}),
 "P(NMe2)3 -> (Me2N)3P=S":    ({"P(NMe2)3":1, "S8":1/8}, {"(Me2N)3PS":1}),
 "H3B.NMe3 B-H -> B-SH":      ({"H3B.NMe3":1, "S8":1/8}, {"H2B(SH).NMe3":1}),
 "H2B=NMe2 B-H -> B-SH":      ({"H2B=NMe2":1, "S8":1/8}, {"HB(SH)NMe2":1}),
 "2 Me2NH -> Me2NSNMe2 + H2S":  ({"Me2NH":2, "S8":2/8}, {"Me2NSNMe2":1, "H2S":1}),
 "2 Me2NH -> Me2NSSNMe2 + H2S": ({"Me2NH":2, "S8":3/8}, {"Me2NSSNMe2":1, "H2S":1}),
 "MeSSMe -> MeSSSMe":         ({"MeSSMe":1, "S8":1/8}, {"MeSSSMe":1}),
 "MeSSSMe -> MeSSSSMe":       ({"MeSSSMe":1, "S8":1/8}, {"MeSSSSMe":1}),

 # round 2
 "Me3N -> Me3N+-S- (amine S-adduct)":     ({"Me3N":1, "S8":1/8}, {"Me3N-S":1}),
 "Me2S -> Me2S=S":                        ({"Me2S":1, "S8":1/8}, {"Me2S=S":1}),
 "MeSCN -> MeSSCN":                       ({"MeSCN":1, "S8":1/8}, {"MeSSCN":1}),
 "2 Me3P=NMe -> 2 Me3P=S + MeN=S=NMe":    ({"Me3P=NMe":2, "S8":3/8}, {"Me3PS":2, "MeNSNMe":1}),
 "P-N link: Me2P(O)NMe2 -> Me2P(O)-S-NMe2": ({"Me2P(O)NMe2":1, "S8":1/8}, {"Me2P(O)SNMe2":1}),
 "N-H: 2 Me2P(O)NHMe -> [..NMe]2S + H2S":  ({"Me2P(O)NHMe":2, "S8":2/8}, {"[Me2P(O)NMe]2S":1, "H2S":1}),
 "homolysis MeS-SMe":                     ({"MeSSMe":1}, {"MeS.":2}),
 "homolysis MeSS-SSMe":                   ({"MeSSSSMe":1}, {"MeSS.":2}),
 "homolysis MeSSS-SSSMe":                 ({"MeS6Me":1}, {"MeSSS.":2}),
 "S8 ring opening (triplet chain)":       ({"S8":1}, {"S8chain":1}),
 "homolysis Me2P(S)-SMe":                 ({"Me2P(S)SMe":1}, {"Me2P(S).":1, "MeS.":1}),
 "homolysis Me2B-SMe":                    ({"Me2BSMe":1}, {"Me2B.":1, "MeS.":1}),
 # round 3: ionic amine route
 "Me3N + S8 -> Me3N+-S8- (zwitterion)":     ({"Me3N":1, "S8":1}, {"Me3N+S8-":1}),
 "Me2NH + S8 -> Me2N-S8-H (neutral)":       ({"Me2NH":1, "S8":1}, {"Me2NS8H":1}),
 "2 Me2NH + S8 -> [Me2NH2+][Me2N-S8-]":     ({"Me2NH":2, "S8":1}, {"[Me2NH2+][Me2NS8-]":1}),
 "3 Me2NH + S8 -> Me2NH.[Me2NH2+][Me2N-S8-]": ({"Me2NH":3, "S8":1}, {"Me2NH.[Me2NH2+][Me2NS8-]":1}),
 "2 MeNH2 + S8 -> [MeNH3+][MeNH-S8-]":      ({"MeNH2":2, "S8":1}, {"[MeNH3+][MeNHS8-]":1}),
}
# standard state: 1 mol/L for every species (solution convention), from xtb's 1 atm: dG += dn*RT*ln(RT/p0 in L/mol)
def ss_corr(lhs, rhs, T):
    dn = sum(rhs.values()) - sum(lhs.values()); return dn * 8.314e-3 * T * __import__("math").log(0.0820574 * T)
def embed(smi, n=12):
    m = Chem.AddHs(Chem.MolFromSmiles(smi))
    cids = list(AllChem.EmbedMultipleConfs(m, numConfs=n, randomSeed=7))
    if not cids:  # e.g. sulfur diimide: distance geometry fails; retry from random coordinates
        cids = list(AllChem.EmbedMultipleConfs(m, numConfs=n, randomSeed=7, useRandomCoords=True, maxAttempts=5000))
    if not cids: raise RuntimeError("embedding failed: " + smi)
    res = AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=2000) if AllChem.MMFFHasAllMoleculeParams(m) else AllChem.UFFOptimizeMoleculeConfs(m, maxIters=2000)
    best = min(range(len(res)), key=lambda i: res[i][1])
    return m, cids[best]
def spin(v): return (v, 0) if isinstance(v, str) else v
def chg_of(smi):
    return Chem.GetFormalCharge(Chem.MolFromSmiles(smi))
def run(name, val):
    global UHF
    smi, UHF = spin(val)
    d = os.path.join(WORK, re.sub(r"[^A-Za-z0-9_.=()-]", "_", name)); os.makedirs(d, exist_ok=True)
    out = os.path.join(d, "xtb.out")
    if not (os.path.exists(out) and "TOTAL FREE ENERGY" in open(out).read()):
        m, cid = embed(smi)
        Chem.MolToXYZFile(m, os.path.join(d, "in.xyz"), confId=cid)
        chg = Chem.GetFormalCharge(m)
        open(os.path.join(d, "x.inp"), "w").write(f"$thermo\n temp={T}\n$end\n")
        with open(out, "w") as f:
            subprocess.run([XTB, "in.xyz", "--ohess", "vtight", "--gfn", "2", "--alpb", "cs2",
                            "--chrg", str(chg), "--uhf", str(UHF), "--input", "x.inp", "-P", "4"], cwd=d, stdout=f, stderr=subprocess.STDOUT,
                           env={**os.environ, "OMP_STACKSIZE": "1G", "OMP_NUM_THREADS": "4"})
    txt = open(out).read()
    for attempt in range(3):  # restart from xtb's displaced geometry if a saddle was found
        m_ = re.findall(r"# imaginary freq\.\s+(\d+)", txt)
        if not m_ or int(m_[-1]) == 0 or not os.path.exists(os.path.join(d, "xtbhess.xyz")): break
        os.replace(os.path.join(d, "xtbhess.xyz"), os.path.join(d, "in.xyz"))
        with open(out, "w") as f:
            subprocess.run([XTB, "in.xyz", "--ohess", "vtight", "--gfn", "2", "--alpb", "cs2",
                            "--chrg", str(chg_of(smi)), "--uhf", str(UHF), "--input", "x.inp", "-P", "4"], cwd=d, stdout=f, stderr=subprocess.STDOUT,
                           env={**os.environ, "OMP_STACKSIZE": "1G", "OMP_NUM_THREADS": "4"})
        txt = open(out).read()
    G = float(re.findall(r"TOTAL FREE ENERGY\s+(-?\d+\.\d+)", txt)[-1])
    m_ = re.findall(r"# imaginary freq\.\s+(\d+)", txt); imag = int(m_[-1]) if m_ else -1
    return G, imag
if __name__ == "__main__":
    G = {}; flags = {}
    for k, s in MOLS.items():
        G[k], flags[k] = run(k, s); print(f"{k:16s} G={G[k]:.6f} Eh imag={flags[k]}", flush=True)
    out = {"T": T, "method": "GFN2-xTB ohess vtight, ALPB(CS2) proxy for liquid S8; 1 M standard state", "G_Eh": G, "imag_flag": flags, "dG_kJmol": {}}
    for r, (lhs, rhs) in RXNS.items():
        dg = (sum(c*G[m] for m, c in rhs.items()) - sum(c*G[m] for m, c in lhs.items())) * HART + ss_corr(lhs, rhs, T)
        out["dG_kJmol"][r] = round(dg, 1); print(f"{r:32s} dG({T:.0f}K) = {dg:7.1f} kJ/mol")
    json.dump(out, open(os.path.join(ROOT, f"sref_{int(T)}K.json"), "w"), indent=1)
