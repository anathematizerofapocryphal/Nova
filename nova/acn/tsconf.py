"""Is a converged SN2 TS in its best shape? Random rotations of the leaving group, relaxed in GFN2/ALPB with the N-C-O core held, then DFT single points on the best ones.
usage: tsconf.py NAME [nstart]. Relative energies only; a lower shape means the TS must be re-searched from it."""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import numpy as np, ts_opt as T, barrier as B
n = sys.argv[1]; N = int(sys.argv[2]) if len(sys.argv) > 2 else 24; w = os.environ.get("TSCONF_DIR") or f"{B.HERE}/work_tsopt/{n}"; p = f"{w}/conf"; os.makedirs(p, exist_ok=True)
nu, el, kind, sh = B.REACTIONS[n]; rmol, _, (a, c), form, brk = B.build(nu, el, kind, sh); B.CHARGE = T.total_charge(n); l = brk[0][1]
sy, X0, _ = B.read_xyz(w + "/ts_conv.xyz"); D = lambda X, i, j: float(np.linalg.norm(X[i] - X[j]))
adj = {x.GetIdx(): {y.GetIdx() for y in x.GetNeighbors()} for x in rmol.GetAtoms()}
def side(i, j):                                     # atoms on j's side of bond i-j
    s, q = {j}, [j]
    while q:
        for y in adj[q.pop()]:
            if y not in s and y != i: s.add(y); q.append(y)
    return sorted(s)
rot = [(i, j) for i, j in ((l, k) for k in adj[l] if k != c)]
rot += [(k, m) for _, k in rot for m in adj[k] if m != l and len(adj[m]) > 1 and not all(sy[y] == "H" for y in adj[m] - {k})]
rot += [(c, k) for k in adj[c] if k != l and len(adj[k]) > 1]   # and the groups on the attacked atom
hold = "".join(f" distance: {i+1}, {j+1}, {D(X0, i, j):.4f}\n" for i, j in ((a, c), (c, l), (a, l)))
open(p + "/c.inp", "w").write("$constrain\n force constant=2.0\n" + hold + "$end\n$opt\n engine=lbfgs\n$end\n")
def spin(X, i, j, t):
    X = X.copy(); u = (X[j] - X[i]) / D(X, i, j); s = side(i, j); v = X[s] - X[j]
    X[s] = X[j] + v * np.cos(t) + np.cross(u, v) * np.sin(t) + np.outer(v @ u, u) * (1 - np.cos(t)); return X
free = [list(f) for f in __import__("rdkit.Chem", fromlist=["Chem"]).GetMolFrags(rmol) if a not in f and c not in f]   # spectator counterion
rng = np.random.default_rng(1); out = []; rej = {}; keep, allowed = T.bond_sets(rmol, B.build(nu, el, kind, sh)[1], form, brk)
for t in range(N + 1):
    X = X0
    if t:
        for i, j in rot: X = spin(X, i, j, rng.uniform(0, 2 * np.pi))
        for f in free:                              # put the counterion somewhere else: random direction from P, random turn, pushed in to contact
            r = [i for i in range(len(X)) if i not in f]; P = next((i for i in r if sy[i] == "P"), l); u = rng.normal(size=3); u /= np.linalg.norm(u)
            q = np.linalg.qr(rng.normal(size=(3, 3)))[0]; q *= np.sign(np.linalg.det(q)); Z = (X[f] - X[f].mean(0)) @ q
            s = next(s for s in np.arange(2.0, 12, 0.1) if np.linalg.norm((X[P] + s * u + Z)[:, None] - X[r][None], axis=-1).min() > 1.8); X = X.copy(); X[f] = X[P] + s * u + Z
        d = np.linalg.norm(X[:, None] - X[None], axis=-1) + 9 * np.eye(len(X))
        if d.min() < 0.85: continue
    B.write_xyz(p + "/i.xyz", sy, X); f = p + "/i.xtbopt.xyz"
    if os.path.exists(f): os.remove(f)
    o = B.xtb("i.xyz --opt --input c.inp --alpb acetonitrile --namespace i", p)
    if not os.path.exists(f): continue
    _, Y, _ = B.read_xyz(f); h, y = T.bond_errors(sy, Y, keep, allowed)
    if h + y: rej[str((h + y)[:2])] = rej.get(str((h + y)[:2]), 0) + 1; continue
    B.write_xyz(p + f"/k{t}.xyz", sy, Y); o = B.xtb(f"k{t}.xyz --sp --alpb acetonitrile --namespace s", p)
    out.append((float(__import__("re").findall(r"TOTAL ENERGY\s+(-?\d+\.\d+)", o)[-1]) * B.H2KJ, t, D(Y, a, c), D(Y, c, l)))
e0 = next(e for e, t, *_ in out if t == 0); uniq = []
for r in sorted(out):
    if not uniq or r[0] - uniq[-1][0] > 0.3: uniq.append(r)
print(n, "rotated bonds", rot, "| kept", len(out), "| rejected", rej, "| xTB kJ/mol vs the converged TS shape:", [(round(e - e0, 1), t, round(x, 2), round(y, 2)) for e, t, x, y in uniq[:10]], flush=True)
res = {}
for e, t, *_ in [r for r in out if r[1] == 0] + [r for r in uniq if r[1] != 0][:int(os.environ.get("TSCONF_NDFT", 4))]:
    _, Y, _ = B.read_xyz(p + f"/k{t}.xyz"); d = B.dft_points(sy, Y, B.EPS_NH3); res[t] = (d["E_tz"] + d["E_d3"] + d["dG_pcm"]) * B.H2KJ
    print(f"  shape {t}: xTB {e - e0:+.1f}  DFT+PCM {res[t] - res[0]:+.1f} kJ/mol", flush=True); json.dump(res, open(p + "/conf.json", "w"))
