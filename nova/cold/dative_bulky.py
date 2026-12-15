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
        "PEt3": "CCP(CC)CC", "BEt3": "CCB(CC)CC"}
ADDUCT = {
    "NEt3-BMe3": "CC[N+](CC)(CC)[B-](C)(C)C", "quin-BMe3": "C[B-](C)(C)[N+]12CCC(CC1)CC2",
    "py-BMe3": "C[B-](C)(C)[n+]1ccccc1", "2pic-BMe3": "Cc1cccc[n+]1[B-](C)(C)C", "26lut-BMe3": "Cc1cccc(C)[n+]1[B-](C)(C)C",
    "PEt3-BMe3": "CC[P+](CC)(CC)[B-](C)(C)C", "NMe3-BEt3": "CC[B-](CC)(CC)[N+](C)(C)C", "PMe3-BEt3": "CC[B-](CC)(CC)[P+](C)(C)C",
    "py-BEt3": "CC[B-](CC)(CC)[n+]1ccccc1", "NEt3-AlMe3": "CC[N+](CC)(CC)[Al-](C)(C)C", "26lut-AlMe3": "Cc1cccc(C)[n+]1[Al-](C)(C)C",
    "NEt3-GaMe3": "CC[N+](CC)(CC)[Ga-](C)(C)C", "py-GaMe3": "C[Ga-](C)(C)[n+]1ccccc1", "PEt3-GaMe3": "CC[P+](CC)(CC)[Ga-](C)(C)C",
}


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


def run():
    Dv.OUT = OUT                       # calc() writes JSON and work dirs here
    orig_embed, orig_uff = AllChem.EmbedMolecule, AllChem.UFFOptimizeMolecule
    for k, smi in list(MONO.items()) + list(ADDUCT.items()):
        if os.path.exists(os.path.join(OUT, k + ".json")):
            continue
        try:
            os.mkdir(os.path.join(OUT, "claim_" + k))
        except FileExistsError:
            continue
        try:
            wd = os.path.join(OUT, "w_" + k); os.makedirs(wd, exist_ok=True)
            start = best_start(k, smi, wd)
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
            print("FAIL", k, repr(e), flush=True)
        finally:
            AllChem.EmbedMolecule, AllChem.UFFOptimizeMolecule = orig_embed, orig_uff
            os.rmdir(os.path.join(OUT, "claim_" + k))


if __name__ == "__main__":
    run()
