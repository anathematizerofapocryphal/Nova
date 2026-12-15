"""ws9 S8 screen (adapted from C0 melt.py): letters, controls and backbone 4-mers in explicit liquid S8 (8 crown S8,
GFN2-xTB MD 400 K, spherical wall, 1-ps pieces with restart). Was: Molten-salt screen: backbone 4-mers in explicit inorganic melts (GFN2-xTB MD, spherical wall).
Melts: NaAlCl4 (1:1 chloroaluminate, 450 K), Na[Al2Cl7] (AlCl3-rich, Lewis-acidic, 450 K), K2S5 polysulfide (500 K).
Each job runs in 1-ps pieces (one xtb call each, ~5-12 min); every piece saves mdrestart + trajectory, so a reset
loses at most one piece. Output per job: res/<job>.json with solute bonds broken/formed (covalent-radius test, persistent
over the last 3 frames of a piece) and close contacts of melt atoms to solute heteroatoms.
Caveat: GFN2 is a screening method; 6 ps at 450-500 K only shows fast (barrier < ~60-70 kJ/mol) chemistry."""
import os, sys, json, time, subprocess, glob
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
XTB = "/tmp/claude-0/s/494505667444/scratchpad/tools/xtb-dist/bin/xtb"
NPS = int(os.environ.get("MELT_PS", 5))
# optional overrides (queue5): solutes, T, number of S8, job-name tag (after "@"), piece length (ps), seed, threads
MD_T = int(os.environ.get("MD_T", 400)); MD_NS8 = int(os.environ.get("MD_NS8", 8)); MD_TAG = os.environ.get("MD_TAG", "")
PIECE = float(os.environ.get("MD_PIECE", 1.0)); SEED = int(os.environ.get("MD_SEED", 7)); MD_THR = os.environ.get("MD_THREADS", "1")
RCOV = dict(H=0.32, B=0.85, C=0.75, N=0.71, O=0.63, P=1.11, S=1.03, Cl=0.99, Al=1.26, Na=1.55, K=1.96)

def unit(name, rng):
    """one formula unit, random orientation, centred: list of (sym, xyz)"""
    if name == "NaAlCl4":
        t = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]) / np.sqrt(3) * 2.13
        at = [("Al", np.zeros(3))] + [("Cl", v) for v in t] + [("Na", np.array([0, 0, -3.3]))]
    elif name == "NaAl2Cl7":
        t = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]) / np.sqrt(3) * 2.13
        a1 = np.array([-1.15, 0, 0]); a2 = np.array([1.15 + 1.1, 0, 0])
        at = [("Al", a1), ("Al", a2), ("Cl", (a1 + a2) / 2 + np.array([0, 1.4, 0]))]
        at += [("Cl", a1 + v) for v in t[1:]] + [("Cl", a2 + v) for v in t[1:]] + [("Na", np.array([0.5, -3.4, 0]))]
    elif name == "S8":         # crown S8 from the GFN2/ALPB optimisation (calc_400K/S8)
        L = open(os.path.join(HERE, "calc_400K", "S8", "xtbopt.xyz")).read().split("\n")[2:10]
        at = [("S", np.array([float(v) for v in l.split()[1:4]])) for l in L]
    elif name == "K2S5":       # zig-zag S5(2-) chain, S-S 2.07 A, plus 2 K+
        s = [np.array([i * 1.7, 1.2 * (i % 2), 0.0]) for i in range(5)]
        at = [("S", p) for p in s] + [("K", np.array([1.7, -2.8, 0])), ("K", np.array([5.1, 3.9, 0]))]
    sy = [a for a, _ in at]; X = np.array([p for _, p in at]); X -= X.mean(0)
    q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    return sy, X @ q.T

MELTS = {"S8": ("S8", MD_T, MD_NS8)}
SOLS = os.environ["MD_SOLS"].split(",") if os.environ.get("MD_SOLS") else ["PMe3", "Me2NH", "Me3N", "MeNH2", "H3B.NMe3", "phosphazene", "aminoborane", "phosphoramidate", "thiazyl_phos"]
JOBS = [f"{m}__{s}{MD_TAG}" for m in MELTS for s in SOLS]

def rxyz(p):
    L = open(p).read().split("\n"); n = int(L[0])
    sy = [l.split()[0] for l in L[2:2 + n]]; X = np.array([[float(v) for v in l.split()[1:4]] for l in L[2:2 + n]])
    return sy, X

def wxyz(p, sy, X, c=""):
    open(p, "w").write(f"{len(sy)}\n{c}\n" + "".join(f"{s} {x:.5f} {y:.5f} {z:.5f}\n" for s, (x, y, z) in zip(sy, X)))

def frames(p):
    L = open(p).read().split("\n"); out = []; i = 0
    while i < len(L) and L[i].strip():
        n = int(L[i]); blk = L[i + 2:i + 2 + n]
        out.append(np.array([[float(v) for v in l.split()[1:4]] for l in blk])); i += n + 2
    return out

def bonds(sy, X, idx):
    B = set()
    for a in idx:
        d = np.linalg.norm(X - X[a], axis=1)
        for b in np.where(d < 1.25 * (RCOV[sy[a]] + np.array([RCOV[s] for s in sy])))[0]:
            if b != a: B.add((min(a, b), max(a, b)))
    return B

def build(job, wd):
    m, s = job.split("__"); s = s.split("@")[0]; uname, T, n = MELTS[m]; rng = np.random.default_rng(SEED)
    sy, X = rxyz(os.path.join(HERE, f"sol_{s}.xyz")); X = X - X.mean(0); nsol = len(sy)
    R0 = np.max(np.linalg.norm(X, axis=1)) + 2.5
    for k in range(n):
        for _ in range(20000):
            us, UX = unit(uname, rng); r = R0 + 3.5 * rng.random() ** 0.5 * (1 + k / n * 1.5)
            v = rng.normal(size=3); c = v / np.linalg.norm(v) * r; P = UX + c
            if np.min(np.linalg.norm(P[:, None] - X[None], axis=2)) > 2.6:
                sy += us; X = np.vstack([X, P]); break
        else:
            raise RuntimeError("packing failed")
    wxyz(os.path.join(wd, "start.xyz"), sy, X, job)
    json.dump(dict(job=job, nsol=nsol, T=T, ps_done=0), open(os.path.join(wd, "state.json"), "w"))

def run_piece(wd, st):
    first = st["ps_done"] == 0
    inp = (f"$md\n temp={st['T']}\n time={PIECE}\n dump=50.0\n step=1.0\n shake=0\n hmass=1\n"
           f" restart={'false' if first else 'true'}\n$end\n$wall\n potential=logfermi\n sphere: auto, all\n$end\n")
    open(os.path.join(wd, "md.inp"), "w").write(inp)
    xyz = "start.xyz" if first else "last.xyz"
    if not first and not os.path.exists(os.path.join(wd, "last.xyz")):
        xyz = "start.xyz"
    cmd = f"ulimit -s unlimited; {XTB} {xyz} --gfn 2 --md --input md.inp --etemp 1000 --iterations 500 > piece.out 2>&1"
    env = dict(os.environ, OMP_NUM_THREADS=MD_THR, OMP_STACKSIZE="2G")
    if first:   # short GFN-FF pre-relaxation of the packed cluster
        subprocess.run(f"ulimit -s unlimited; {XTB} start.xyz --gfnff --opt crude --input md.inp > pre.out 2>&1; "
                       f"[ -f xtbopt.xyz ] && mv xtbopt.xyz start.xyz", shell=True, cwd=wd, env=env)
    subprocess.run(cmd, shell=True, cwd=wd, env=env)
    fr = frames(os.path.join(wd, "xtb.trj"))
    if len(fr) < 0.75 * PIECE / 0.05:      # a 1-ps piece dumps 20 frames; fewer means xtb stopped early
        os.replace(os.path.join(wd, "piece.out"), os.path.join(wd, f"piece_fail_{st['ps_done'] + 1:02d}.out"))
        raise RuntimeError(f"piece stopped early ({len(fr)} frames); see piece_fail_*.out")
    k = len(glob.glob(os.path.join(wd, "traj_*.xyz"))) + 1
    os.replace(os.path.join(wd, "xtb.trj"), os.path.join(wd, f"traj_{k:02d}.xyz"))
    sy, _ = rxyz(os.path.join(wd, "start.xyz")); wxyz(os.path.join(wd, "last.xyz"), sy, fr[-1])
    st["ps_done"] = round(st["ps_done"] + PIECE, 4); json.dump(st, open(os.path.join(wd, "state.json"), "w"))

def analyse(job, wd):
    st = json.load(open(os.path.join(wd, "state.json"))); n = st["nsol"]
    sy, X0 = rxyz(os.path.join(wd, "start.xyz")); sol = range(n)
    b0 = {b for b in bonds(sy, X0, sol) if b[1] < n}
    trj = sorted(glob.glob(os.path.join(wd, "traj_*.xyz"))); last = frames(trj[-1])[-3:]
    persist = set.intersection(*[bonds(sy, F, sol) for F in last])
    broken = sorted(b0 - {b for b in persist if b[1] < n}); formed = sorted(b for b in persist if b not in b0)
    lab = lambda b: f"{sy[b[0]]}{b[0]}-{sy[b[1]]}{b[1]}"
    het = [i for i in sol if sy[i] in ("N", "O", "S", "P", "B")]
    F = last[-1]; cont = {}
    for i in het:
        d = np.linalg.norm(F[n:] - F[i], axis=1); j = int(np.argmin(d)) + n
        if d.min() < 3.0: cont[f"{sy[i]}{i}"] = f"{sy[j]} {d.min():.2f}"
    res = dict(job=job, T=st["T"], ps=st["ps_done"], n_solute=n, bonds_broken=[lab(b) for b in broken],
               bonds_formed_to_solute=[lab(b) for b in formed], heteroatom_contacts_lt3A=cont)
    os.makedirs(os.path.join(HERE, "res_md"), exist_ok=True)
    json.dump(res, open(os.path.join(HERE, "res_md", job + ".json"), "w"), indent=1)
    return res

def claim(job):
    try:
        os.mkdir(os.path.join(HERE, "claim_" + job)); return True
    except FileExistsError:
        return False

FAILED = []
def main():
    for job in JOBS:
        if os.path.exists(os.path.join(HERE, "res_md", job + ".json")) or not claim(job):
            continue
        wd = os.path.join(HERE, "ckpt_md", job); os.makedirs(wd, exist_ok=True)
        try:
            if not os.path.exists(os.path.join(wd, "state.json")):
                build(job, wd)
            st = json.load(open(os.path.join(wd, "state.json")))
            while st["ps_done"] < NPS - 1e-6:
                t = time.time(); run_piece(wd, st)
                print(f"{time.strftime('%H:%M')} {job}: {st['ps_done']}/{NPS} ps ({time.time() - t:.0f} s)", flush=True)
            r = analyse(job, wd)
            print(f"DONE {job}: broken {r['bonds_broken']} formed {r['bonds_formed_to_solute']}", flush=True)
        except Exception as e:
            print(f"FAIL {job}: {e}", flush=True)
            FAILED.append(job)
        finally:
            os.rmdir(os.path.join(HERE, "claim_" + job))

if __name__ == "__main__":
    main()
    if FAILED and "run" in sys.argv: sys.exit(1)   # runner mode: report failures
