"""Can a polytype stripe pattern (prism face) template the tacticity of an adsorbed vinyl polymer?

Template: Lewis-acid sites (AlH3, Al fixed) at the positions of same-sublattice atoms in successive layers of a
prism face: z_j = j*d, x_j = cumulative lateral shift; layer j hexagonal -> shift reverses (zigzag), cubic -> continues.
Reader: poly(acrylonitrile) n-mer CH3-[CH2-CH(CN)]n-H; each nitrile N is held (fixed) on a template point,
the stiff-anchor limit of coordination to a surface site; the rest of the chain relaxes.
For every stereosequence (meso/racemo dyads) and template, GFN2-xTB (ALPB hexane) optimisation from several
random starts; E_min kept ('n_bound' field = converged flag). Output: energy of each stereosequence on each template.
Usage: python tactic_read.py WORKER NWORKERS
"""
import json, os, sys, itertools, subprocess, time
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

XTB = "/tmp/claude-0/s/494505667444/scratchpad/tools/xtb-dist/bin/xtb"
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "tactic"); os.makedirs(OUT, exist_ok=True)
N = 4                      # monomers
D, SHIFT = 2.52, 1.78      # SiC layer spacing and lateral shift (A)
HEIGHT = 3.2               # Al sites sit this far out of the surface plane... chain lies above them
TEMPLATES = {"cccc": "cccc", "hhhh": "hhhh", "hchc": "hchc", "cchh": "cchh"}
NSTART = 5


def template_xyz(seq):
    """Al positions: layer j in the (x,z) surface plane, y = 0; seq[j] = character of layer j"""
    x, s, out = 0.0, 1.0, []
    for j, ch in enumerate(seq):
        out.append((x, 0.0, j * D))
        if j < len(seq) - 1:
            if ch == "h" and j > 0:
                s = -s
            x += s * SHIFT
    return np.array(out)


def stereo_smiles(dyads):
    """build CH3-[CH2-CH(C#N)]n-H with given chirality pattern; dyads string over {m, r} of length n-1"""
    chis = ["@"]
    for d in dyads:
        chis.append(chis[-1] if d == "m" else ("@@" if chis[-1] == "@" else "@"))
    s = "C" + "".join(f"C[C{c}H](C#N)" for c in chis) + "C"     # CH3 end group (no radical at the chain end)
    return s


def build(dyads, seq, seed):
    """embed the chain with its nitrile N atoms exactly on the template points (fixed later in xTB)"""
    from rdkit.Geometry import Point3D
    from rdkit.Chem import rdForceFieldHelpers as FF
    m = Chem.AddHs(Chem.MolFromSmiles(stereo_smiles(dyads)))
    nitN = [a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() == "N"]
    T = template_xyz(seq)
    if AllChem.EmbedMolecule(m, randomSeed=seed) < 0:
        raise RuntimeError("embed failed")
    mp = FF.MMFFGetMoleculeProperties(m)
    ff = FF.MMFFGetMoleculeForceField(m, mp)
    for a in range(len(nitN)):          # pull the N atoms into the template's distance pattern
        for b in range(a + 1, len(nitN)):
            dab = float(np.linalg.norm(T[a] - T[b]))
            ff.MMFFAddDistanceConstraint(nitN[a], nitN[b], False, dab, dab, 500.0)
    ff.Minimize(maxIts=5000)
    X = m.GetConformer().GetPositions()
    P = X[nitN]; pc, tc = P.mean(0), T.mean(0)
    U, S, Vt = np.linalg.svd((P - pc).T @ (T - tc)); dd = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1, 1, dd]) @ U.T
    X = (R @ (X - pc).T).T + tc
    rmsd = float(np.sqrt(((X[nitN] - T) ** 2).sum(1).mean()))
    if rmsd > 0.3:
        raise RuntimeError(f"template not reached, rmsd {rmsd:.2f}")
    X[nitN] = T                          # snap exactly (tiny residual) and fix in xTB
    syms = [a.GetSymbol() for a in m.GetAtoms()]
    return syms, X, nitN


def xtb_opt(syms, X, fixed, wd):
    os.makedirs(wd, exist_ok=True)
    open(os.path.join(wd, "s.xyz"), "w").write(f"{len(syms)}\n\n" + "".join(f"{s} {x:.5f} {y:.5f} {z:.5f}\n" for s, (x, y, z) in zip(syms, X)))
    open(os.path.join(wd, "c.inp"), "w").write(f"$fix\n atoms: {','.join(str(i+1) for i in fixed)}\n$end\n$opt\n maxcycle=800\n$end\n")
    env = dict(os.environ, OMP_NUM_THREADS="1", OMP_STACKSIZE="2G")
    out = subprocess.run(f"ulimit -s unlimited; timeout 900 {XTB} s.xyz --opt --input c.inp --alpb hexane", shell=True, cwd=wd,
                         env=env, capture_output=True, text=True).stdout
    E = None
    for line in out.splitlines():
        if "TOTAL ENERGY" in line:
            E = float(line.split()[3])
    conv = "GEOMETRY OPTIMIZATION CONVERGED" in out
    return E, conv


def jobs():
    dy = ["".join(p) for p in itertools.product("mr", repeat=N - 1)]
    dy = sorted(set(min(d, d[::-1]) for d in dy))     # chain reversal symmetry (approximate: ends differ by one CH3)
    dy = ["".join(p) for p in itertools.product("mr", repeat=N - 1)]   # keep all; ends are different
    return [(t, d) for t in TEMPLATES for d in dy]


if __name__ == "__main__":
    w, n = int(sys.argv[1]), int(sys.argv[2])
    for i, (t, d) in enumerate(jobs()):
        if i % n != w: continue
        fn = os.path.join(OUT, f"{t}_{d}.json")
        if os.path.exists(fn): continue
        t0 = time.time(); res = []
        for s in range(NSTART):
            try:
                syms, X, fx = build(d, TEMPLATES[t], 100 + s)
                E, nb = xtb_opt(syms, X, fx, os.path.join(OUT, f"w_{t}_{d}_{s}"))
            except Exception as ex:
                E, nb = None, repr(ex)
            res.append(dict(seed=s, E=E, n_bound=nb))
        ok = [r for r in res if r["E"] is not None]
        best = min(ok, key=lambda r: r["E"]) if ok else None
        json.dump(dict(template=t, dyads=d, runs=res, E_min=best["E"] if best else None,
                       n_bound_at_min=best["n_bound"] if best else None, sec=time.time() - t0), open(fn, "w"), indent=1)
        print(f"{t} {d}: E_min={best['E'] if best else None} bound={best['n_bound'] if best else None} [{time.time()-t0:.0f}s]", flush=True)
    print("ALLDONE", flush=True)
