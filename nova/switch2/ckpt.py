"""Checkpointed DFT for WS4 (coordinator rule, 14 Dec: a restart may lose at most ~15 min).
- Every SCF writes a PySCF chkfile each iteration (mf.chkfile) and restarts from it (init_guess='chk').
- Each finished SCF energy is stored at once in chk/<tag>.part.json, so finished steps are never redone.
Drop-in replacements: dft() for inorganic/readout.dft, run_dft() for solvolysis/run.run_dft."""
import os, json
HERE = os.path.dirname(os.path.abspath(__file__)); CHK = os.path.join(HERE, "chk"); os.makedirs(CHK, exist_ok=True)
TAG = "untagged"


def _scf(mol, xc, unrestricted, eps, key):
    from pyscf import dft as D
    mf = (D.UKS(mol) if unrestricted else D.RKS(mol)).density_fit(); mf.xc = xc
    mf.conv_tol = 1e-8 if xc == "m062x" else 1e-9; mf.max_cycle = 200
    if xc == "m062x": mf.grids.level = 4
    if eps is not None:
        mf = mf.PCM(); mf.with_solvent.method = "IEF-PCM"; mf.with_solvent.eps = eps
    ck = os.path.join(CHK, key + ".chk"); mf.chkfile = ck
    if os.path.exists(ck): mf.init_guess = "chk"
    e = float(mf.kernel())
    if not mf.converged:
        mf = mf.newton(); e = float(mf.kernel())
    return e, bool(mf.converged)


def _part(tag):
    p = os.path.join(CHK, tag + ".part.json")
    return p, (json.load(open(p)) if os.path.exists(p) else {})


def dft(syms, X, q, upe, eps=None, tag=None):
    """= readout.dft (M06-2X/TZVP gas + PCM from SVP), checkpointed. eps defaults to readout.EPS."""
    from pyscf import gto, lib
    import readout as R
    lib.num_threads(1)
    tag = tag or TAG; eps = R.EPS if eps is None else eps
    at = "\n".join(f"{s} {x} {y} {z}" for s, (x, y, z) in zip(syms, X))
    p, d = _part(tag)
    for k, basis, e_ in (("tz", "def2-tzvp", None), ("svp", "def2-svp", None), ("pcm", "def2-svp", eps)):
        if k in d: continue
        mol = gto.M(atom=at, basis=basis, charge=q, spin=upe, verbose=0)
        d[k] = _scf(mol, "m062x", bool(upe), e_, f"{tag}_{k}")
        json.dump(d, open(p, "w"))
    return dict(E_tz=d["tz"][0], dG_pcm=d["pcm"][0] - d["svp"][0], conv=d["tz"][1] and d["svp"][1] and d["pcm"][1])


def dft_tagged(syms, X, q, upe):
    return dft(syms, X, q, upe)


def run_dft(smi, solvents):
    """= solvolysis/run.run_dft (B3LYP/TZVP gas, D3BJ, PCM from SVP), with chkfiles; results saved per step as before."""
    import run as RUN
    from pyscf import gto, lib
    lib.num_threads(1)
    d = RUN.load(smi); lines = d["xyz"].strip().splitlines()[2:]; sid = RUN.sid(smi)
    def mol(b): return gto.M(atom="\n".join(lines), basis=b, verbose=0)
    if "E_gas" not in d:
        d["E_gas"], d["gas_conv"] = _scf(mol("def2-tzvp"), "b3lyp", False, None, f"{sid}_tz"); RUN.save(d)
    if "E_d3" not in d:
        from pyscf.dispersion import dftd3
        d["E_d3"] = float(dftd3.DFTD3Dispersion(mol("sto-3g"), xc="b3lyp", version="d3bj").get_dispersion()["energy"]); RUN.save(d)
    if "E_gas_svp" not in d:
        d["E_gas_svp"], _ = _scf(mol("def2-svp"), "b3lyp", False, None, f"{sid}_svp"); RUN.save(d)
    d.setdefault("dG_pcm_svp", {})
    for s in sorted(solvents):
        if s in d["dG_pcm_svp"]: continue
        e, _ = _scf(mol("def2-svp"), "b3lyp", False, RUN.SOLVENTS[s][2], f"{sid}_pcm{s}")
        d["dG_pcm_svp"][s] = e - d["E_gas_svp"]; RUN.save(d)
    return smi


def clean(tag):
    """remove the chkfiles and part file of a finished task (keeps disk small)."""
    for f in os.listdir(CHK):
        b = f.rsplit(".", 1)[0]
        if f == tag + ".part.json" or (f.endswith(".chk") and b.startswith(tag + "_") and b[len(tag) + 1:] in ("tz", "svp", "pcm")) \
           or (f.endswith(".chk") and b.startswith(tag + "_pcm")):
            os.remove(os.path.join(CHK, f))
