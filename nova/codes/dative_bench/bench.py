"""Benchmark functionals for dative binding against Brown's gas-phase data.
Single points on the stored xTB geometries (work_dative/<name>/h.xtbopt.xyz), def2-TZVP, density fitting.
Functionals: B3LYP-D3BJ (stored), PBE0-D3BJ, M06-2X (D3 zero-damping 'd3zero'), DF-MP2.
Writes one json per (species, functional)."""
import json, os, sys
from pyscf import gto, dft, lib
from pyscf.dispersion import dftd3
lib.num_threads(1)
HERE = os.path.dirname(os.path.abspath(__file__)); W = os.path.join(HERE, "..", "work_dative")
SP = ["BMe3", "AlMe3", "NMe3", "NH3", "PMe3", "pyridine", "BMe3.NMe3", "BMe3.NH3", "BMe3.PMe3", "BMe3.pyridine", "AlMe3.NMe3"]
FUN = {"pbe0-d3bj": ("pbe0", "d3bj"), "m062x-d3zero": ("m062x", "d3zero"), "df-mp2": ("mp2", None)}
def atoms(n):
    return "\n".join(open(os.path.join(W, n.replace(".", "_"), "h.xtbopt.xyz")).read().strip().splitlines()[2:])
for f, (xc, d) in FUN.items():
    for n in SP:
        out = os.path.join(HERE, f"{n}__{f}.json")
        if os.path.exists(out): continue
        mol = gto.M(atom=atoms(n), basis="def2-tzvp", verbose=0)
        if xc == "mp2":
            from pyscf import scf, mp
            mf = scf.RHF(mol).density_fit(); mf.kernel()
            e = float(mf.e_tot + mp.MP2(mf).density_fit().run().e_corr)
        else:
            mf = dft.RKS(mol).density_fit(); mf.xc = xc; mf.grids.level = 4
            e = float(mf.kernel())
        ed = 0.0
        if d:
            ed = float(dftd3.DFTD3Dispersion(mol, xc=xc, version=d).get_dispersion()["energy"])
        json.dump({"E": e, "E_disp": ed, "conv": bool(mf.converged)}, open(out, "w"))
        print(n, f, e + ed, flush=True)
print("ALLDONE")
