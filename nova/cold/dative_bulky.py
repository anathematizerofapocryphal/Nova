"""Steric tuning of dative links: bulkier bases/acids, same composite level as cellmodels/dative.py.
Differences from dative.py: 6 RDKit conformers, each GFN2-optimised, lowest kept (ethyl groups have conformers).
Resumable, one JSON per species in cold/dative_bulky/, mkdir claims so several workers can share the queue.
Run: python dative_bulky.py   (from any dir; runs until the queue is empty)"""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "cellmodels"))
import dative as Dv
from rdkit import Chem
from rdkit.Chem import AllChem

OUT = os.path.join(HERE, "dative_bulky"); os.makedirs(OUT, exist_ok=True)
MONO = {"NEt3": "CCN(CC)CC", "quin": "C1CN2CCC1CC2", "py": "c1ccncc1", "2pic": "Cc1ccccn1", "26lut": "Cc1cccc(C)n1",
        "PEt3": "CCP(CC)CC", "BEt3": "CCB(CC)CC", "NMe2Et": "CCN(C)C", "NMeEt2": "CCN(C)CC",
        # round 2 (queue.py): more donor types and acids for the 111 K / 184 K windows and AlMe3 dimerisation
        "THF": "C1CCOC1", "THT": "C1CCSC1", "OEt2": "CCOCC", "SEt2": "CCSCC", "dmap": "CN(C)c1ccncc1",
        "BCl3": "ClB(Cl)Cl", "AlEt3": "CC[Al](CC)CC", "GaEt3": "CC[Ga](CC)CC", "Al2Me6": "C[Al](C)C.C[Al](C)C"}
ADDUCT = {
    "BMeF2": "CB(F)F", "SMe2-BMeF2": "C[S+](C)[B-](C)(F)F", "OMe2-BMeF2": "C[O+](C)[B-](C)(F)F", "MeCN-BMeF2": "CC#[N+][B-](C)(F)F", "NMe3-BMeF2": "C[N+](C)(C)[B-](C)(F)F", "PMe3-BMeF2": "C[P+](C)(C)[B-](C)(F)F",
    "NMe2Et-BMeF2": "CC[N+](C)(C)[B-](C)(F)F", "NMe2Et-BEt3": "CC[N+](C)(C)[B-](CC)(CC)CC", "NMeEt2-BMeF2": "CC[N+](C)(CC)[B-](C)(F)F", "NMeEt2-BEt3": "CC[N+](C)(CC)[B-](CC)(CC)CC",
    "PEt3-BMeF2": "CC[P+](CC)(CC)[B-](C)(F)F", "PEt3-BEt3": "CC[P+](CC)(CC)[B-](CC)(CC)CC",
    "NEt3-BMeF2": "CC[N+](CC)(CC)[B-](C)(F)F", "NEt3-BEt3": "CC[N+](CC)(CC)[B-](CC)(CC)CC",
    "NEt3-BMe3": "CC[N+](CC)(CC)[B-](C)(C)C", "quin-BMe3": "C[B-](C)(C)[N+]12CCC(CC1)CC2",
    "py-BMe3": "C[B-](C)(C)[n+]1ccccc1", "2pic-BMe3": "Cc1cccc[n+]1[B-](C)(C)C", "26lut-BMe3": "Cc1cccc(C)[n+]1[B-](C)(C)C",
    "PEt3-BMe3": "CC[P+](CC)(CC)[B-](C)(C)C", "NMe3-BEt3": "CC[B-](CC)(CC)[N+](C)(C)C", "PMe3-BEt3": "CC[B-](CC)(CC)[P+](C)(C)C",
    "py-BEt3": "CC[B-](CC)(CC)[n+]1ccccc1", "NEt3-AlMe3": "CC[N+](CC)(CC)[Al-](C)(C)C", "26lut-AlMe3": "Cc1cccc(C)[n+]1[Al-](C)(C)C",
    "NEt3-GaMe3": "CC[N+](CC)(CC)[Ga-](C)(C)C", "py-GaMe3": "C[Ga-](C)(C)[n+]1ccccc1", "PEt3-GaMe3": "CC[P+](CC)(CC)[Ga-](C)(C)C",
    # round 2, aimed at C2H6 184 K (92-105 kJ/mol)
    "THF-BH3": "[BH3-][O+]1CCCC1", "THT-BH3": "[BH3-][S+]1CCCC1", "SEt2-BH3": "CC[S+](CC)[BH3-]",
    "py-BF3": "F[B-](F)(F)[n+]1ccccc1", "quin-BF3": "F[B-](F)(F)[N+]12CCC(CC1)CC2", "THF-BF3": "F[B-](F)(F)[O+]1CCCC1",
    "OEt2-BF3": "CC[O+](CC)[B-](F)(F)F", "MeCN-BCl3": "CC#[N+][B-](Cl)(Cl)Cl", "OMe2-BCl3": "C[O+](C)[B-](Cl)(Cl)Cl",
    "SMe2-BCl3": "C[S+](C)[B-](Cl)(Cl)Cl", "py-AlMe3": "C[Al-](C)(C)[n+]1ccccc1", "dmap-BMe3": "C[B-](C)(C)[n+]1ccc(N(C)C)cc1",
    # round 2, aimed at CH4 111 K (55-64) and at letter sets with O/S/N/P donors on one reader
    "THF-GaMe3": "C[Ga-](C)(C)[O+]1CCCC1", "THT-GaMe3": "C[Ga-](C)(C)[S+]1CCCC1", "THF-AlMe3": "C[Al-](C)(C)[O+]1CCCC1",
    "THT-AlMe3": "C[Al-](C)(C)[S+]1CCCC1", "OEt2-AlMe3": "CC[O+](CC)[Al-](C)(C)C", "SEt2-GaMe3": "CC[S+](CC)[Ga-](C)(C)C",
    "quin-GaMe3": "C[Ga-](C)(C)[N+]12CCC(CC1)CC2", "2pic-GaMe3": "Cc1cccc[n+]1[Ga-](C)(C)C", "dmap-BEt3": "CC[B-](CC)(CC)[n+]1ccc(N(C)C)cc1",
    "NMe3-AlEt3": "CC[Al-](CC)(CC)[N+](C)(C)C", "NMe3-GaEt3": "CC[Ga-](CC)(CC)[N+](C)(C)C", "THF-AlEt3": "CC[Al-](CC)(CC)[O+]1CCCC1",
    "PMe3-GaEt3": "CC[Ga-](CC)(CC)[P+](C)(C)C",
}


def al2me6_start(wd):
    """Methyl-bridged Al2Me6 (D2h) built by hand; atom order follows AddHs of 'C[Al](C)C.C[Al](C)C'."""
    import numpy as np
    heavy = {0: (1.69, 0, 0), 1: (0, 1.31, 0), 2: (0, 2.25, 1.72), 3: (0, 2.25, -1.72),
             4: (-1.69, 0, 0), 5: (0, -1.31, 0), 6: (0, -2.25, 1.72), 7: (0, -2.25, -1.72)}
    own = {0: [1, 5], 2: [1], 3: [1], 4: [1, 5], 6: [5], 7: [5]}
    X = [np.array(heavy[i], float) for i in range(8)]; sy = ["C", "Al", "C", "C", "C", "Al", "C", "C"]
    for c in (0, 2, 3, 4, 6, 7):
        u = X[c] - np.mean([X[a] for a in own[c]], axis=0); u /= np.linalg.norm(u)
        e1 = np.cross(u, [0.3, 0.5, 0.8]); e1 /= np.linalg.norm(e1); e2 = np.cross(u, e1)
        for f in (0, 2.0944, 4.1888):
            X.append(X[c] + 1.09 * (u / 3 + 0.9428 * (np.cos(f) * e1 + np.sin(f) * e2))); sy.append("H")
    f = os.path.join(wd, "start_dimer.xyz"); Dv.wxyz(f, sy, np.array(X)); Dv.xtb("start_dimer.xyz --opt", wd)
    return os.path.join(wd, "xtbopt.xyz")


def best_start(name, smi, wd):
    m = Chem.AddHs(Chem.MolFromSmiles(smi)); ids = AllChem.EmbedMultipleConfs(m, 6, randomSeed=7)
    sy = [a.GetSymbol() for a in m.GetAtoms()]; best = None
    for i in ids:
        try:
            AllChem.UFFOptimizeMolecule(m, confId=i)
        except Exception:
            pass
        Dv.wxyz(os.path.join(wd, f"c{i}.xyz"), sy, m.GetConformer(i).GetPositions())
        o = Dv.xtb(f"c{i}.xyz --opt --namespace c{i}", wd)
        e = [float(l.split()[3]) for l in o.splitlines() if "TOTAL ENERGY" in l]
        if e and os.path.exists(os.path.join(wd, f"c{i}.xtbopt.xyz")) and (best is None or e[-1] < best[0]):
            best = (e[-1], i)
    return os.path.join(wd, f"c{best[1]}.xtbopt.xyz")


def run(only=None):
    Dv.OUT = OUT                       # calc() writes JSON and work dirs here
    orig_embed, orig_uff = AllChem.EmbedMolecule, AllChem.UFFOptimizeMolecule
    ok = True
    for k, smi in list(MONO.items()) + list(ADDUCT.items()):
        if only and k not in only:
            continue
        if os.path.exists(os.path.join(OUT, k + ".json")):
            continue
        try:
            os.mkdir(os.path.join(OUT, "claim_" + k))
        except FileExistsError:
            continue
        try:
            wd = os.path.join(OUT, "w_" + k); os.makedirs(wd, exist_ok=True)
            start = al2me6_start(wd) if k == "Al2Me6" else best_start(k, smi, wd)
            sy, X = Dv.rxyz(start)
            # hand the best conformer to calc(): it embeds from SMILES, so override its embedding with these coords
            def emb(m, randomSeed=7, _X=X):
                conf = Chem.Conformer(m.GetNumAtoms())
                for i, x in enumerate(_X):
                    conf.SetAtomPosition(i, x.tolist())
                m.RemoveAllConformers(); m.AddConformer(conf); return 0
            AllChem.EmbedMolecule = emb; AllChem.UFFOptimizeMolecule = lambda m, *a, **kw: 0
            Dv.calc(k, smi); print("done", k, flush=True)
        except Exception as e:
            print("FAIL", k, repr(e), flush=True); ok = False
        finally:
            AllChem.EmbedMolecule, AllChem.UFFOptimizeMolecule = orig_embed, orig_uff
            os.rmdir(os.path.join(OUT, "claim_" + k))


    return ok


if __name__ == "__main__":
    sys.exit(0 if run(sys.argv[1:] or None) else 1)   # python dative_bulky.py [name ...]
