"""Continue an unconverged DFT TS optimisation from work_tsopt/<name>/ts_dft.xyz with more steps,
then recompute the composite barrier through ts_opt.run (its resume branch reuses ts_dft.xyz).
Usage: python ts_continue.py NAME [MAXSTEPS]"""
import os, sys, shutil
import numpy as np
import barrier as B, ts_opt as T
from rdkit import Chem
name = sys.argv[1]; maxsteps = int(sys.argv[2]) if len(sys.argv) > 2 else 150
wd = os.path.join(os.path.dirname(os.path.abspath(__file__)), "work_tsopt", name)
B.CHARGE = Chem.GetFormalCharge(Chem.MolFromSmiles(B.SHUTTLE[B.REACTIONS[name][3]])) if B.REACTIONS[name][3] else 0
syms, X, _ = B.read_xyz(os.path.join(wd, "ts_dft.xyz"))
k = 1
while os.path.exists(os.path.join(wd, f"ts_dft.try{k}.xyz")): k += 1
shutil.copy(os.path.join(wd, "ts_dft.xyz"), os.path.join(wd, f"ts_dft.try{k}.xyz"))
from pyscf import gto, dft, lib
from pyscf.geomopt.geometric_solver import optimize
lib.num_threads(1)
mol = gto.M(atom=[(s, tuple(x)) for s, x in zip(syms, X)], basis="def2-svp", charge=B.CHARGE, verbose=0)
mf = dft.RKS(mol).density_fit(); mf.xc = "b3lyp"; mf.disp = "d3bj"; mf.conv_tol = 1e-9; mf.max_cycle = 300
mf.diis_space = 12; mf.level_shift = 0.1
mf = mf.PCM(); mf.with_solvent.method = "IEF-PCM"; mf.with_solvent.eps = B.EPS_NH3
mol_ts = optimize(mf, transition=True, hessian="first+last", maxsteps=maxsteps, prefix=os.path.join(wd, f"geomeTRIC_cont{k}"))
B.write_xyz(os.path.join(wd, "ts_dft.xyz"), [mol_ts.atom_symbol(i) for i in range(mol_ts.natm)], mol_ts.atom_coords(unit="Angstrom"), "continued")
print("TS continuation finished; recomputing composite", flush=True)
oj = os.path.join(T.OUT, name + ".json")
if os.path.exists(oj): shutil.move(oj, oj.replace(".json", f".unconverged{k}.json"))
print(T.run(name), flush=True)
