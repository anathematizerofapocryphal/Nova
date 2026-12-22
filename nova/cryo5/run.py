"""Workstream 5 task queue. Usage: python run.py [NPROC]   (resumes: finished tasks have res/<task>.json)
Task kinds (priority order):
  coh:<solute>            GFN-FF cohesive energy of a 16-molecule cluster (Hildebrand delta route)
  md:<fam>:<seq>:<solv>:<seed>   GFN-FF explicit-solvent MD of an 8-mer (shape, solvation, burial)
  smd:<solute>            B3LYP/def2-SVP SMD solvation free energies in each cryo/exotic solvent (+ NH3 ref)
  rx:<fam>:<solv>         GFN2-xTB reactive MD of a 4-mer in a reactive solvent (bonds formed/broken)"""
import os, sys, json, time, traceback, numpy as np
os.environ.setdefault("PYSCF_MAX_MEMORY", "3000")
os.environ.update(OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
from multiprocessing import Pool
from common import *   # noqa
from rdkit import Chem
from rdkit.Chem import AllChem

NCL = 16


def wall_inp(R, T=300.0):
    # xtb reads the sphere radius in bohr (verified: "radius" printed in A = input * 0.529); R is given in A
    return f"$wall\n   potential=logfermi\n   sphere: {R / 0.52917721:.2f}, all\n   temp={T:.0f}\n   beta=6.0\n$end\n"


def md_inp(T, ps, dump_fs, step=2.0, hmass=4, shake=1, restart=False):
    return (f"$md\n   temp={T}\n   time={ps}\n   dump={dump_fs}\n   step={step}\n   hmass={hmass}\n   shake={shake}\n"
            f"   nvt=true\n   velo=false\n" + ("   restart=true\n" if restart else "") + "$end\n")


def md_segments(w, start, method, T, total_ps, dump_fs, wall, nat, step=2.0, hmass=4, shake=1, chrg=0,
                first_ps=2.0, target_s=600):
    """xtb MD run in restartable pieces of ~target_s wall time (checkpoint rule: <= 15 min of work lost).
    Finished piece k leaves seg_k.rst (xtb mdrestart: coordinates + velocities), seg_k.trj and seg_k.json
    (written last, marks the piece done). A rerun continues after the last finished piece. Every piece builds
    a fresh GFN-FF topology: reusing a topology file makes this xtb build segfault in the SHAKE setup."""
    import shutil
    seg = lambda k, e: os.path.join(w, f"seg_{k}.{e}")
    done, k, ps_next = 0.0, 0, first_ps
    dps = dump_fs / 1000.0
    while os.path.exists(seg(k, "json")):
        j = json.load(open(seg(k, "json")))
        if len(read_xyz_frames(seg(k, "trj"), nat)) < round(j["ps"] / dps):   # piece cut short (killed xtb exits cleanly)
            for i in range(k, k + 1000):
                for e in ("json", "trj", "rst"):
                    if os.path.exists(seg(i, e)): os.remove(seg(i, e))
            break
        done += j["ps"]; ps_next = j["next_ps"]; k += 1
    while done < total_ps - 1e-6:
        ps = max(dps, round(min(ps_next, total_ps - done) / dps) * dps); t0 = time.time()
        run_xtb(w, f"{start} {method} --md", inp=md_inp(T, round(ps, 4), dump_fs, step, hmass, shake, restart=k > 0) + wall,
                chrg=chrg, restart_from=seg(k - 1, "rst") if k else None)
        if not (os.path.exists(os.path.join(w, "xtbmdok")) and os.path.exists(os.path.join(w, "mdrestart"))):
            raise RuntimeError(f"MD piece {k} failed")
        if len(read_xyz_frames(os.path.join(w, "xtb.trj"), nat)) < round(ps / dps):   # "MD is unstable" exit
            if step <= 0.5: raise RuntimeError(f"MD piece {k} unstable at step 0.5 fs")
            step /= 2; hmass = 1; continue                                          # retry this piece, smaller step
        shutil.copy(os.path.join(w, "mdrestart"), seg(k, "rst")); os.replace(os.path.join(w, "xtb.trj"), seg(k, "trj"))
        el = time.time() - t0; ps_next = min(total_ps, max(dps, ps * target_s / max(el, 1.0)))
        save(seg(k, "json"), dict(ps=ps, wall_s=el, next_ps=ps_next)); done += ps; k += 1
    fr = []
    for i in range(k): fr += read_xyz_frames(seg(i, "trj"), nat)
    return fr


def pack_once(w, build_fn):
    """pack + compress once; reuse start.xyz and the wall radius after a restart"""
    meta = os.path.join(w, "meta.json")
    if os.path.exists(meta) and os.path.exists(os.path.join(w, "start.xyz")): return json.load(open(meta))["R"]
    return build_fn()


def task_coh(name, wd):
    smi = solute_smiles(name)
    E1, syms, X, m = opt_single(smi, os.path.join(wd, "iso"))
    V = vdw_volume(m, X); rng = np.random.default_rng(1)
    w = os.path.join(wd, "cl"); os.makedirs(w, exist_ok=True)

    def build_cl():
        R = (3 * NCL * V * 4.0 / (4 * np.pi)) ** (1 / 3)
        for f in (1.0, 1.25, 1.5, 1.8, 2.2):             # big flexible 4-mers need a looser start
            try: S, P, _ = pack([(syms, X)] * NCL, R * f, rng); R *= f; break
            except RuntimeError: continue
        else: raise RuntimeError("pack failed")
        open(os.path.join(w, "start.xyz"), "w").write(xyz(S, P)); save(os.path.join(w, "meta.json"), dict(R=R)); return R
    R = pack_once(w, build_cl); S = [l.split()[0] for l in open(os.path.join(w, "start.xyz")).read().split("\n")[2:] if l.strip()]
    T = 250.0
    fr = md_segments(w, "start.xyz", "--gfnff", T, 40, 10000, wall_inp(R + 2, T), len(S), first_ps=10)
    Eint, strain, nbad = [], [], 0
    nat = len(syms)
    for k, F in enumerate(fr[-3:]):                      # relax with the topology of the last MD piece
        fj = os.path.join(w, f"frame{k}.json")           # checkpoint: one result per relaxed frame
        if os.path.exists(fj):
            j = json.load(open(fj)); nbad += j.get("bad", 0)
            if "Eint" in j: Eint.append(j["Eint"]); strain.append(j["strain"])
            continue
        open(os.path.join(w, f"f{k}.xyz"), "w").write(xyz(S, F))
        run_xtb(w, f"f{k}.xyz --gfnff --opt loose", inp=wall_inp(R + 2, T), fresh=False)
        if os.path.exists(os.path.join(w, "NOT_CONVERGED")) or not os.path.exists(os.path.join(w, "xtbopt.xyz")):
            save(fj, {}); continue
        Y = read_xyz_frames(os.path.join(w, "xtbopt.xyz"), len(S))[0]; os.remove(os.path.join(w, "xtbopt.xyz"))
        # interaction energy = E(cluster) - sum E(fragments), all single points with fresh topology
        wf = os.path.join(w, f"sp{k}"); os.makedirs(wf, exist_ok=True)
        open(os.path.join(wf, "s.xyz"), "w").write(xyz(S, Y)); Ef = run_xtb(wf, "s.xyz --gfnff --sp")
        nb = [l for l in open(os.path.join(wf, "out.log")) if "#bonds" in l]
        Efr, nbf = [], 0
        for j in range(NCL):
            wj = os.path.join(wf, f"m{j}"); os.makedirs(wj, exist_ok=True)
            open(os.path.join(wj, "s.xyz"), "w").write(xyz(S[j * nat:(j + 1) * nat], Y[j * nat:(j + 1) * nat]))
            Efr.append(run_xtb(wj, "s.xyz --gfnff --sp"))
            nbf += sum(int(l.split()[-1]) for l in open(os.path.join(wj, "out.log")) if "#bonds" in l)
        if not nb or int(nb[0].split()[-1]) != nbf or None in Efr or Ef is None:
            nbad += 1; save(fj, dict(bad=1)); continue  # fresh topology saw an intermolecular bond: reject frame
        Eint.append((Ef - sum(Efr)) / NCL); strain.append(float(np.mean(Efr) - E1))
        save(fj, dict(Eint=Eint[-1], strain=strain[-1]))
    return dict(smiles=smi, E_iso=E1, V_vdw_A3=V, M=mass(syms), N=NCL, Eint_per_mol=Eint, strain=strain,
                Ecoh_kJ=[-e for e in Eint], Ecoh_mean=-np.mean(Eint) if Eint else None, frames_rejected=nbad,
                natoms=len(syms), **({"iso_syms": syms, "iso_xyz": np.asarray(X).tolist()} if name.startswith("eng:") else {}))


def bonds_of(m):
    return [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in m.GetBonds()]


def contact_bonds(S, X, own, scale=1.15):
    """intermolecular pairs closer than scale*(sum of covalent radii): new bonds"""
    pt = Chem.GetPeriodicTable(); r = np.array([pt.GetRcovalent(s) for s in S])
    D = np.linalg.norm(X[:, None] - X[None], axis=2); lim = scale * (r[:, None] + r[None])
    I, J = np.where(np.triu((D < lim) & (own[:, None] != own[None]), 1))
    return [(int(i), int(j), S[i], S[j], round(float(D[i, j]), 2)) for i, j in zip(I, J)]


def task_md(fam, seq, solv, seed, wd):
    T, rho, comp = SOLV_MD[solv]
    if fam == "eng": from eng import build_eng8; m, bb, smi = build_eng8(seq)
    else: m, bb, smi = build(fam, seq)
    p = AllChem.ETKDGv3(); p.randomSeed = 11 + seed
    if AllChem.EmbedMolecule(m, p) < 0:                       # crowded shell designs: random coordinates, then without torsion knowledge
        p.useRandomCoords = True; p.maxIterations = 200
        if AllChem.EmbedMolecule(m, p) < 0:
            p.useBasicKnowledge = p.useExpTorsionAnglePrefs = False
            if AllChem.EmbedMolecule(m, p) < 0: raise RuntimeError("embedding failed")
    syms = [a.GetSymbol() for a in m.GetAtoms()]; X = m.GetConformer().GetPositions()
    w = os.path.join(wd, "md"); os.makedirs(w, exist_ok=True)

    def build_box():
        w0 = os.path.join(wd, "sol"); os.makedirs(w0, exist_ok=True)
        if not os.path.exists(os.path.join(w0, "xtbopt.log")): open(os.path.join(w0, "s.xyz"), "w").write(xyz(syms, X))
        resume_opt(w0, "s.xyz"); run_xtb(w0, "s.xyz --gfnff --opt", chrg=Chem.GetFormalCharge(m))
        Xo = read_xyz_frames(os.path.join(w0, "xtbopt.xyz"), len(syms))[0]
        pieces = [(syms, Xo)]; msolv = 0.0
        for s, n in comp:
            mm, cf = embed(s); sy = [a.GetSymbol() for a in mm.GetAtoms()]
            pieces += [(sy, cf[0])] * n; msolv += mass(sy) * n
        rng = np.random.default_rng(seed)
        order = [pieces[0]] + [pieces[i] for i in rng.permutation(np.arange(1, len(pieces)))]
        Vtot = (msolv / rho + mass(syms) / 1.2) / NA * 1e24
        R = (3 * Vtot / (4 * np.pi)) ** (1 / 3) * 1.03
        for f in (1.4, 1.6, 1.8, 2.0):
            try: S, P, own = pack(order, R * f, rng, center_first=True); break
            except RuntimeError: continue
        if not os.path.exists(os.path.join(w, "xtbopt.log")): open(os.path.join(w, "s.xyz"), "w").write(xyz(S, P))
        resume_opt(w, "s.xyz")
        run_xtb(w, "s.xyz --gfnff --opt loose", inp=wall_inp(R, T))     # compress into the wall
        os.replace(os.path.join(w, "xtbopt.xyz"), os.path.join(w, "start.xyz")); save(os.path.join(w, "meta.json"), dict(R=R))
        return R
    R = pack_once(w, build_box); S = [l.split()[0] for l in open(os.path.join(w, "start.xyz")).read().split("\n")[2:] if l.strip()]
    fr = md_segments(w, "start.xyz", "--gfnff", T, 400, 2000, wall_inp(R, T), len(S), first_ps=4)
    if len(fr) < 50: raise RuntimeError(f"MD too short: {len(fr)} frames")
    n = len(syms); bbi = [i for _, i in bb]; resi = np.array([r for r, _ in bb]); heavy = [i for i in range(n) if syms[i] != "H"]
    solh = [i for i in range(n, len(S)) if S[i] != "H"]
    B = bonds_of(m); prod = fr[len(fr) // 4:]
    rg, ee, nlc, coord, bur, bare, maxb = [], [], [], [], [], [], []
    for F in prod:
        Y = F[bbi]; rg.append(float(np.sqrt(((Y - Y.mean(0)) ** 2).sum(1).mean())))
        ee.append(float(np.linalg.norm(Y[0] - Y[-1])))
        D = np.linalg.norm(Y[:, None] - Y[None], axis=2)
        nlc.append(int(np.triu((D < 6.0) & (np.abs(resi[:, None] - resi[None]) >= 3), 1).sum()))
        Dsv = np.linalg.norm(F[heavy][:, None] - F[solh][None], axis=2)
        cn = (Dsv < 5.0).sum(1); coord.append(float(cn.mean())); bare.append(float((cn == 0).mean()))
        com = F.mean(0); bur.append(float(np.linalg.norm(F[:n].mean(0) - com) / R))
        maxb.append(max(np.linalg.norm(F[i] - F[j]) for i, j in B))
    last = fr[-1]
    return dict(fam=fam, seq=seq, solv=solv, T=T, seed=seed, R_wall=R, n_solute=n, n_total=len(S), frames=len(fr),
                Rg_mean=np.mean(rg), Rg_sd=np.std(rg), Rg_first=rg[0], Rg_last=rg[-1], ee_mean=np.mean(ee),
                nonlocal_contacts_mean=np.mean(nlc), solvent_CN_per_heavy=np.mean(coord),
                frac_heavy_no_solvent=np.mean(bare), com_offset_over_R=np.mean(bur), com_offset_last=bur[-1],
                max_bond_len=max(maxb), new_intermolecular_bonds=contact_bonds(S, last, np.r_[np.zeros(n, int), np.ones(len(S) - n, int)])[:20],
                Rg_series=[round(x, 2) for x in rg[::5]])


def task_smd(name, wd):
    from pyscf import gto, dft, lib
    lib.num_threads(1)
    path = os.path.join(RES, f"smd_{name.replace(':', '_')}.partial.json")
    d = json.load(open(path)) if os.path.exists(path) else {}
    if "xyz" not in d:
        smi = solute_smiles(name)
        E, syms, X, m = opt_single(smi, os.path.join(wd, "ff"), nconf=6)
        w = os.path.join(wd, "g2"); os.makedirs(w, exist_ok=True)
        if not os.path.exists(os.path.join(w, "xtbopt.log")): open(os.path.join(w, "s.xyz"), "w").write(xyz(syms, X))
        resume_opt(w, "s.xyz")
        run_xtb(w, "s.xyz --gfn 2 --opt", chrg=Chem.GetFormalCharge(m))
        Y = read_xyz_frames(os.path.join(w, "xtbopt.xyz"), len(syms))[0]
        d = dict(smiles=smi, syms=syms, xyz=Y.tolist(), charge=Chem.GetFormalCharge(m), dG_smd_kJ={}); save(path, d)
    mol = gto.M(atom=[(s, p) for s, p in zip(d["syms"], d["xyz"])], basis="def2-svp", charge=d["charge"],
                verbose=0, max_memory=int(os.environ.get("PYSCF_MAX_MEMORY", "3000")))
    def chk(mf, tag):                    # checkpoint: PySCF writes the chkfile every SCF cycle; restart from it
        mf.chkfile = os.path.join(wd, f"{tag}.chk")
        if os.path.exists(mf.chkfile): mf.init_guess = "chk"
        return mf
    g = chk(dft.RKS(mol, xc="b3lyp").density_fit(), "gas"); g.conv_tol = 1e-8; g.max_cycle = 200; eg = g.kernel(); dm = g.make_rdm1()
    if not g.converged: raise RuntimeError("gas SCF not converged")
    d["E_gas_Eh"] = eg
    for sv, desc in SMD.items():
        if sv in d["dG_smd_kJ"]: continue
        s = dft.RKS(mol, xc="b3lyp").density_fit().SMD(); s.with_solvent.solvent_descriptors = desc
        if mol.natm > 40: s.with_solvent.lebedev_order = 17   # default 302 pts/atom: dense cavity matrices OOM at ~100 atoms
        s.conv_tol = 1e-8; s.max_cycle = 200; chk(s, f"smd_{sv}")
        e = s.kernel() if s.init_guess == "chk" else s.kernel(dm0=dm)
        d["dG_smd_kJ"][sv] = (e - eg) * HART if s.converged else None; save(path, d)
    os.remove(path); return d


def task_rx(fam, solv, wd):
    """GFN2-xTB MD (no SHAKE, 1 fs): can GFN2 see the backbone react with CO2 / S8 / nitrate melt?"""
    T, rho, comp = SOLV_MD[solv]
    comp = [(s, max(1, n // 2)) for s, n in comp]              # ~150 solvent atoms: first shell only
    m, bb, smi = build(fam, "apbs")
    AllChem.EmbedMolecule(m, randomSeed=5)
    syms = [a.GetSymbol() for a in m.GetAtoms()]; X = m.GetConformer().GetPositions()
    w = os.path.join(wd, "md"); os.makedirs(w, exist_ok=True)

    def build_box():
        w0 = os.path.join(wd, "sol"); os.makedirs(w0, exist_ok=True)
        if not os.path.exists(os.path.join(w0, "xtbopt.log")): open(os.path.join(w0, "s.xyz"), "w").write(xyz(syms, X))
        resume_opt(w0, "s.xyz"); run_xtb(w0, "s.xyz --gfn 2 --opt")
        Xo = read_xyz_frames(os.path.join(w0, "xtbopt.xyz"), len(syms))[0]
        pieces = [(syms, Xo)]; msolv = 0.0
        for s, n in comp:
            mm, cf = embed(s); sy = [a.GetSymbol() for a in mm.GetAtoms()]; pieces += [(sy, cf[0])] * n; msolv += mass(sy) * n
        rng = np.random.default_rng(3)
        order = [pieces[0]] + [pieces[i] for i in rng.permutation(np.arange(1, len(pieces)))]
        R = (3 * (msolv / rho + mass(syms) / 1.2) / NA * 1e24 / (4 * np.pi)) ** (1 / 3) * 1.03
        for f in (1.4, 1.6, 1.8, 2.0):
            try: S, P, own = pack(order, R * f, rng, center_first=True); break
            except RuntimeError: continue
        if not os.path.exists(os.path.join(w, "xtbopt.log")): open(os.path.join(w, "s.xyz"), "w").write(xyz(S, P))
        resume_opt(w, "s.xyz")
        run_xtb(w, "s.xyz --gfnff --opt loose", inp=wall_inp(R, T))   # cheap compression with the force field
        os.replace(os.path.join(w, "xtbopt.xyz"), os.path.join(w, "start.xyz")); save(os.path.join(w, "meta.json"), dict(R=R))
        return R
    R = pack_once(w, build_box); S = [l.split()[0] for l in open(os.path.join(w, "start.xyz")).read().split("\n")[2:] if l.strip()]
    fr = md_segments(w, "start.xyz", "--gfn 2", T, 10, 100, wall_inp(R, T), len(S), step=1.0, hmass=2, shake=0, first_ps=0.2)
    if len(fr) < 10: raise RuntimeError(f"MD too short: {len(fr)} frames")
    n = len(syms); pt = Chem.GetPeriodicTable(); r = np.array([pt.GetRcovalent(s) for s in S])

    def bondset(F, sc):
        D = np.linalg.norm(F[:, None] - F[None], axis=2)
        I, J = np.where(np.triu(D < sc * (r[:, None] + r[None]), 1)); return set(zip(I.tolist(), J.tolist()))
    b0 = {b for b in bondset(fr[0], 1.25) if b[0] < n or b[1] < n}
    blast = {b for b in bondset(fr[-1], 1.15) if b[0] < n or b[1] < n}
    blast_loose = {b for b in bondset(fr[-1], 1.35) if b[0] < n or b[1] < n}
    broken = sorted(b for b in b0 if b not in blast_loose)
    formed = sorted(b for b in blast if b not in b0)
    lab = lambda b: f"{S[b[0]]}{b[0]}-{S[b[1]]}{b[1]}"
    return dict(fam=fam, solv=solv, T=T, n_solute=n, n_total=len(S), frames=len(fr), ps=len(fr) * 0.1,
                broken=[lab(b) for b in broken], formed=[lab(b) for b in formed],
                broken_heavy=[lab(b) for b in broken if "H" not in (S[b[0]], S[b[1]])],
                formed_heavy=[lab(b) for b in formed if "H" not in (S[b[0]], S[b[1]])])


def tasks():
    """ordered by value (coordinator 15 Dec 22:31): engineered cold-liquid designs first, then the rest of the original
    deliverable, then explicit-solvent MD of shell designs, then replicas"""
    from eng import ENG, REFS, MDX, dim2_pairs
    sol = list(CALIB) + [k for k in LETTERS if k != "L_p_acetonitrile"] + \
          [f"mono:{f}" for f in FAMS if f != "mixPA_BN_one"] + [f"tet:{f}" for f in FAMS]
    T = [f"coh:ref:{k}" for k in REFS]
    E, D = [f"coh:eng:{k}" for k in ENG], [f"dim2:{a}:{b}" for a, b in dim2_pairs()]
    # 22 Dec 18:20: best-dimer l12 does not reproduce the measured values (r2 0.17), so only the polar self-pairs stay up front;
    # the rest of dim2 goes to the very end. mdx jobs in jobs_c10.txt are offered to container 10 and run here only as a last resort.
    hot = [d for d in D if d in ("dim2:MeOH:MeOH", "dim2:AcNH2:AcNH2", "dim2:C2H6:AcNH2", "dim2:N2:iBu", "dim2:CO2:iBu", "dim2:MeCN:MeCN", "dim2:CH4:MeCN")]
    T += hot + E
    T += [f"coh:poly:{p}" for p in POLY] + [f"coh:apo:{p}" for p in APOLAR] + [f"coh:{s}" for s in sol]
    MDS = [(f, q, s) for s in SOLV_MD for f in ("phosphoramidate", "aminoborane") for q in ("aaaaaaaa", "apbsapbs")]
    T += [f"md:{f}:{q}:{s}:0" for f, q, s in MDS]
    smd = list(LETTERS) + [f"mono:{f}" for f in FAMS if f != "mixPA_BN_one"] + [f"tet:{f}" for f in FAMS]
    T += [f"smd:{s}" for s in smd]
    T += [f"mdx:{k}:{s}:0" for s in ("CH4", "N2", "C2H6", "CO2") for k in MDX]
    T += [f"rx:{f}:{s}" for s in ("CO2", "S8", "LiKNO3") for f in FAMS]
    T += [f"md:{f}:{q}:{s}:1" for f, q, s in MDS]
    T += [f"mdx:{k}:{s}:1" for s in ("CH4", "N2") for k in MDX]
    f = os.path.join(HERE, "jobs_c10.txt"); c10 = [l.strip() for l in open(f) if l.strip() and l[0] != "#"] if os.path.exists(f) else []
    T = [t for t in T if t not in c10] + [d for d in D if d not in hot] + c10
    return T


def fname(t): return os.path.join(RES, t.replace(":", "_") + ".json")


SEM = None


def init(sem):
    global SEM; SEM = sem


def run(t):
    if os.path.exists(fname(t)) or os.path.exists(fname(t)[:-5] + ".skip"): return t, "skip"
    if t.startswith(("smd:", "dim:", "dim2:")):
        SEM.acquire()                       # at most 3 DFT processes at once (16 GB container)
    try: return _run(t)
    finally:
        if t.startswith(("smd:", "dim:", "dim2:")): SEM.release()


def _run(t):
    wd = os.path.join(WORK, t.replace(":", "_")); os.makedirs(wd, exist_ok=True); t0 = time.time()
    try:
        k, *a = t.split(":")
        if k == "coh": d = task_coh(":".join(a), wd)
        elif k == "md": d = task_md(a[0], a[1], a[2], int(a[3]), wd)
        elif k == "smd": d = task_smd(":".join(a), wd)
        elif k == "rx": d = task_rx(a[0], a[1], wd)
        elif k == "mdx": d = task_md("eng", ":".join(a[:3]), a[3], int(a[4]), wd)
        elif k == "dim2":
            import eng, common; d = eng.task_dim2(a[0], a[1], wd, RES, common)
        elif k == "dim":
            import eng, common; d = eng.task_dim(a[0], a[1], wd, RES, common)
        d["task"] = t; d["wall_s"] = time.time() - t0
        save(fname(t), json.loads(json.dumps(d, default=float)))
        import shutil; shutil.rmtree(wd, ignore_errors=True)   # scratch rule: delete work dir after each task
        return t, f"ok {time.time() - t0:.0f}s"
    except Exception:
        e = os.path.join(RES, t.replace(":", "_") + ".err")
        if os.path.exists(e): open(e[:-4] + ".skip", "w").write("failed twice\n")   # retry once, then skip
        open(e, "a").write(traceback.format_exc())
        return t, "ERR"


if __name__ == "__main__":
    os.makedirs(RES, exist_ok=True)
    only = sys.argv[2] if len(sys.argv) > 2 else None
    T = [t for t in tasks() if not os.path.exists(fname(t)) and not os.path.exists(fname(t)[:-5] + ".skip")
         and (only is None or t.startswith(only))]
    if not T: print(time.strftime("%H:%M"), "QUEUE EMPTY", flush=True)
    from multiprocessing import BoundedSemaphore
    sem = BoundedSemaphore(3)
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else os.cpu_count(), initializer=init, initargs=(sem,),
              maxtasksperchild=1) as p:
        for t, s in p.imap_unordered(run, T, chunksize=1):
            print(time.strftime("%H:%M"), t, s, flush=True)
