"""HF solvolysis barriers from bond-checked guesses (guess2.py). Usage: python ts3.py HF_PN2|HF_POC2   (resumes)
1. converged TS search (ts_opt.ts_dft, FD Hessians, rounds), exactly 1 imaginary mode required;
2. the TS is pushed 0.25 A both ways along that mode and minimised; one side must have the reactant's bonds and the
   other side different ones, or the TS is rejected (this check would have caught the 15 Dec errors);
3. composite G at the TS and the reactant complex; barrier from the more stable of complex and separated reactants.
Neutral path only: substrate protonation by HF is not included."""
import sys, os, json, numpy as np
import guess2, barrier as B, ts_opt as T, precx as P, conn
from pyscf.data import elements
name = sys.argv[1]; wd = f"{B.HERE}/work_tsopt/{name}"; out = f"{T.OUT}/{name}.json"
if os.path.exists(out) or os.path.exists(f"{B.HERE}/PAUSED"): sys.exit(0)
s, X, _ = B.read_xyz(f"{wd}/ts_guess_in.xyz")
rm, pm, *_ = B.build(*B.REACTIONS[name]); MR, MP = conn.mol_bonds(rm), conn.mol_bonds(pm)
st, Xt, txt = T.ts_dft(s, np.array(X), wd); H = T.fd_hessian(st, Xt, wd, "conv"); ni, low = T.n_imag(st, Xt, H)
if ni != 1:
    print("REJECTED:", ni, "imaginary modes", low); sys.exit(1)
m = np.repeat([elements.MASSES[elements.charge(a)] for a in st], 3)
q = (np.linalg.eigh(H / np.sqrt(np.outer(m, m)))[1][:, 0] / np.sqrt(m)).reshape(-1, 3); q /= np.abs(q).max()
side = {}
for tag, sg in (("plus", 1), ("minus", -1)):
    sc, Xc = P.opt_min(st, Xt + sg * 0.25 * q, wd, tag="irc_" + tag)
    b = conn.bonds(sc, Xc); side[tag] = "reactant" if b == MR else "product" if b == MP else "other: " + str(sorted(b ^ MR))
print("sides", side, flush=True)
if list(side.values()).count("reactant") != 1:
    print("REJECTED: does not connect the reactant to something else"); sys.exit(1)
r = [t for t in side if side[t] == "reactant"][0]; _, Xr, _ = B.read_xyz(f"{wd}/irc_{r}_done.xyz")
Gt = P.G_comp(st, Xt, wd, "tsG"); Gc = P.G_comp(st, np.array(Xr), wd, "cxG"); Gs = P.G_sep(name)
json.dump(dict(name=name, model=guess2.M, T=B.T, ts_check=txt, sides=side, dG_vs_separated=Gt - Gs, dG_complex=Gc - Gs,
               dG_act=Gt - min(Gs, Gc), note="neutral path, 1 M, neat HF; barrier from the lower of complex/separated"), open(out, "w"), indent=1)
print(open(out).read(), flush=True)
