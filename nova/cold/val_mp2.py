"""Method check for the Brown validation pairs (B3LYP-D3BJ composite gave Me3N-BMe3 52 vs exp 73.6 kJ/mol).
At the same GFN2 geometries: DF-MP2 and SCS-MP2 / def2-TZVP, with and without counterpoise, plus B3LYP-D3BJ with CP.
dE = E(acid, relaxed) + E(base, relaxed) - E(adduct); CP: interaction energy in the dimer basis + deformation.
dH298 = dE + thermal H from the GFN2 RRHO in the dative JSONs. Writes cold/val_mp2.txt."""
import os, sys, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); DV = os.path.join(HERE, "..", "cellmodels", "dative")
from pyscf import gto, scf, mp, dft, lib
lib.num_threads(1); H2KJ = 2625.4996


def rx(name):
    f = os.path.join(DV, "w_" + name, "xtbopt.xyz")
    fb = os.path.join(HERE, "dative_bulky", "w_" + name, "xtbopt.xyz")
    if not os.path.exists(f) and os.path.exists(fb):
        f = fb
    if not os.path.exists(f):   # work dir was cleaned: redo the same GFN2 optimisation (same SMILES, seed, settings)
        sys.path.insert(0, os.path.join(HERE, "..", "cellmodels")); import dative as Dv
        from rdkit import Chem; from rdkit.Chem import AllChem
        wd = os.path.join(HERE, "val_geom", name); os.makedirs(wd, exist_ok=True); f = os.path.join(wd, "xtbopt.xyz")
        m = Chem.AddHs(Chem.MolFromSmiles(Dv.species()[name])); AllChem.EmbedMolecule(m, randomSeed=7); AllChem.UFFOptimizeMolecule(m)
        Dv.wxyz(os.path.join(wd, "s.xyz"), [x.GetSymbol() for x in m.GetAtoms()], m.GetConformer().GetPositions())
        Dv.xtb("s.xyz --opt tight", wd)
    L = open(f).read().split("\n"); n = int(L[0])
    return [(l.split()[0], tuple(float(v) for v in l.split()[1:4])) for l in L[2:2 + n]]


def energies(atoms, ghost=(), b3=True):
    at = [("X-" + s if i in ghost else s, x) for i, (s, x) in enumerate(atoms)]
    mol = gto.M(atom=at, basis="def2-tzvp", verbose=0, max_memory=int(os.environ.get("MP2MEM", "3000")))   # MB per job; 15 GB box
    mf = scf.RHF(mol).density_fit(); mf.conv_tol = 1e-9; mf.kernel()
    pt = mp.MP2(mf).density_fit(); pt.kernel(with_t2=False)   # amplitudes are not used; holding them ran big pairs out of memory
    eos, ess = pt.e_corr_os if hasattr(pt, "e_corr_os") else None, pt.e_corr_ss if hasattr(pt, "e_corr_ss") else None
    r = dict(mp2=mf.e_tot + pt.e_corr, scs=(mf.e_tot + 1.2 * eos + ess / 3) if eos is not None else None, b3=None)
    if b3:
        k = dft.RKS(mol).density_fit(); k.xc = "b3lyp"; k.disp = "d3bj"; k.conv_tol = 1e-9; r["b3"] = k.kernel()
    return r


def split(adduct, acid_el):
    """Indices of the acid fragment: the connected component of the B/Al/Ga atom once the dative bond is cut.
    (The first version took only one bond shell, which split ethyl groups in BEt3 adducts.)"""
    X = np.array([x for _, x in adduct]); s = [a for a, _ in adduct]
    rc = {"H": 0.32, "B": 0.85, "C": 0.75, "N": 0.71, "O": 0.63, "F": 0.64, "Al": 1.26, "P": 1.11, "S": 1.03, "Ga": 1.24, "Cl": 0.99}
    c = next(i for i, a in enumerate(s) if a == acid_el)
    def bonded(i, j):
        if i == c and s[j] in ("N", "P", "O", "S"): return False
        if j == c and s[i] in ("N", "P", "O", "S"): return False
        return np.linalg.norm(X[i] - X[j]) < 1.2 * (rc[s[i]] + rc[s[j]])
    acid, todo = {c}, [c]
    while todo:
        i = todo.pop()
        for j in range(len(s)):
            if j not in acid and bonded(i, j):
                acid.add(j); todo.append(j)
    return sorted(acid)


if __name__ == "__main__":
  out = []
  for b, a, exp in (("NMe3", "BMe3", 73.6), ("PMe3", "BMe3", 69.0)):
      k = f"{b}-{a}"; AB = rx(k); ia = split(AB, "B"); ib = [i for i in range(len(AB)) if i not in ia]
      J = {n: json.load(open(os.path.join(DV, n + ".json"))) for n in (a, b, k)}
      dHt = (J[a]["H_rrho_298"] + J[b]["H_rrho_298"] - J[k]["H_rrho_298"]) * H2KJ
      E_AB = energies(AB)
      E_a_relax, E_b_relax = energies(rx(a)), energies(rx(b))
      E_a_frz = energies([AB[i] for i in ia]); E_b_frz = energies([AB[i] for i in ib])
      E_a_cp = energies(AB, ghost=set(ib)); E_b_cp = energies(AB, ghost=set(ia))
      line = [f"{k}: exp {exp}  (thermal dH {dHt:+.1f})"]
      for m in ("b3", "mp2", "scs"):
          if E_AB[m] is None:
              continue
          raw = (E_a_relax[m] + E_b_relax[m] - E_AB[m]) * H2KJ + dHt
          bsse = ((E_a_frz[m] - E_a_cp[m]) + (E_b_frz[m] - E_b_cp[m])) * H2KJ
          line.append(f"  {m:4s} dH298 raw {raw:6.1f}  CP {raw - bsse:6.1f}  (BSSE {bsse:4.1f})  err(CP) {raw - bsse - exp:+6.1f}")
      out += line; print("\n".join(line), flush=True)
  open(os.path.join(HERE, "val_mp2.txt"), "w").write("\n".join(out) + "\n")
