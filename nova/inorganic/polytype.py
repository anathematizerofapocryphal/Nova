"""Polytype (stacking-sequence) genes: does a screw dislocation copy the layer sequence, and when does copying fail?

Solid-on-solid Monte Carlo on an L x L square lattice of columns.  Each atom carries a close-packing position
q in {0,1,2} (A,B,C); hard rule q(z) != q(z-1).  Layer z-1 is 'h' if q(z)==q(z-2), else 'c'.
Energies (units of kT):
  lateral bond to a same-layer neighbour: J if same position, J*(1-f) if different (a partial-dislocation core)
  stacking: +eps for each 'h' layer created (eps>0 favours cubic; eps~0 for SiC/ZnS-like crystals)
  driving force dmu; add/remove with checkerboard Metropolis, so the kink site is at equilibrium when dmu=0.
A screw dislocation of Burgers vector b layers sits at the lattice centre; bonds crossing the cut connect layer z
to layer z+b (helicoid).  Copy fidelity = fraction of grown (column, layer) pairs whose h/c character equals the
character b layers below (period-b periodicity).  b=0 control: flat crystal growing by 2D nucleation, checked
against the seed period.
"""
import json, sys, os, time
import numpy as np

SEEDS = {4: [0, 1, 2, 1], 6: [0, 1, 2, 0, 2, 1], 5: [0, 1, 2, 0, 1], 3: [0, 1, 2]}   # 4H, 6H, (5-layer), 3C


def hc(Q, z):
    """h/c character of layer z-1 given atoms at z, z-2 (vectorised over columns); -1 where undefined"""
    a, c = Q[..., z], Q[..., z - 2]
    out = np.where(a == c, 1, 0)
    return np.where((a < 0) | (c < 0), -1, out)


def run(b, J, f, dmu, eps=0.0, L=40, grow=30, seed=0, seq_period=4, max_sweeps=200000):
    rng = np.random.default_rng(seed)
    per = b if b > 0 else seq_period
    seq = SEEDS[per]
    Z = 8 + per + grow + 12
    cx = cy = L // 2 - 1
    X, Y = np.meshgrid(np.arange(L), np.arange(L), indexing="ij")
    th = np.mod(np.arctan2(Y - cy - 0.5, X - cx - 0.5), 2 * np.pi)
    base = 6
    H = (base + np.floor(b * th / (2 * np.pi))).astype(int) if b > 0 else np.full((L, L), base + per)
    Q = -np.ones((L, L, Z), np.int8)
    for z in range(Z):
        Q[..., z] = np.where(np.arange(Z)[z] <= H, seq[z % per], -1)
    H0 = H.copy()
    # neighbour index arrays and helicoid shifts: dirs (+x,-x,+y,-y); open boundaries
    nb = []
    for dx, dy in [(1, 0), (-1, 0), (0, 1), (0, -1)]:
        nx, ny = X + dx, Y + dy
        ok = (nx >= 0) & (nx < L) & (ny >= 0) & (ny < L)
        s = np.zeros((L, L), int)
        if b > 0:
            # crossing from row cy (below the cut) to cy+1 (above) at x>cx: layer z <-> z-b; reverse: z+b
            if dy == 1:  s[(Y == cy) & (X > cx)] = -b
            if dy == -1: s[(Y == cy + 1) & (X > cx)] = +b
        nb.append((np.clip(nx, 0, L - 1), np.clip(ny, 0, L - 1), ok, s))
    colour = (X + Y) % 2

    def lateral(z, qv, mask):
        """summed lateral bond energy for a (hypothetical) atom of position qv at height z in each masked column"""
        e = np.zeros((L, L))
        for nx, ny, ok, s in nb:
            zz = z + s
            valid = ok & mask & (zz >= 0) & (zz < Z)
            zc = np.clip(zz, 0, Z - 1)
            qn = Q[nx, ny, zc]
            has = valid & (H[nx, ny] >= zz) & (qn >= 0)
            e += np.where(has, np.where(qn == qv, J, J * (1 - f)), 0.0)
        return e

    def stack(z, qv):
        zc2 = np.clip(z - 2, 0, Z - 1)
        q2 = Q[X, Y, zc2]
        return np.where((z - 2 >= 0) & (q2 == qv), eps, 0.0)

    sweeps = 0; t0 = time.time()
    inner = (np.abs(X - cx) < L // 2 - 4) & (np.abs(Y - cy) < L // 2 - 4)
    target = H0 + grow
    while sweeps < max_sweeps:
        for col in (0, 1):
            m = colour == col
            add = rng.random((L, L)) < 0.5
            # ---- additions
            z = H + 1
            ma = m & add & (z < Z - 1)
            zc = np.clip(z, 0, Z - 1)
            qb = Q[X, Y, np.clip(z - 1, 0, Z - 1)].astype(int)
            qv = ((qb + rng.integers(1, 3, (L, L))) % 3).astype(np.int8)   # one of the two positions allowed over qb
            dE = 2 * J - lateral(z, qv, ma) + stack(z, qv) - dmu - np.log(2.0)   # Hastings: 2 labels proposed
            acc = ma & (rng.random((L, L)) < np.exp(-np.clip(dE, 0, 50)))
            Q[X[acc], Y[acc], zc[acc]] = qv[acc]; H[acc] += 1
            # ---- removals of the top atom
            z = H.copy()
            mr = m & ~add & (z > 1)
            zc = np.clip(z, 0, Z - 1)
            qt = Q[X, Y, zc]
            Q[X[mr], Y[mr], zc[mr]] = -1; H[mr] -= 1          # tentatively remove to compute its bonds cleanly
            dE_add = 2 * J - lateral(z, qt, mr) + stack(z, qt) - dmu - np.log(2.0)
            accr = mr & (rng.random((L, L)) < np.exp(-np.clip(-dE_add, 0, 50)))
            back = mr & ~accr
            Q[X[back], Y[back], zc[back]] = qt[back]; H[back] += 1
        sweeps += 1
        if np.median((H - H0)[inner]) >= grow:
            break
    # ---- copy fidelity on grown region of inner columns
    good = tot = 0; layer_err = []
    zmin = int(H0.max()) + 3
    for z in range(zmin, int(np.max(H[inner])) - 1):
        msk = inner & (H >= z)
        c_now = hc(Q, z)[msk]
        c_ref = hc(Q, z - per)[msk]
        ok = (c_now >= 0) & (c_ref >= 0)
        if ok.sum() < 20: continue
        g = (c_now[ok] == c_ref[ok]).sum(); good += g; tot += ok.sum()
        layer_err.append(1 - g / ok.sum())
    fid = good / max(tot, 1)
    same = n = 0
    for z in range(zmin, int(np.max(H[inner])) + 1):
        a, bq = Q[:-1, :, z], Q[1:, :, z]
        cut = np.zeros_like(a, bool)
        okk = (a >= 0) & (bq >= 0); same += (a[okk] == bq[okk]).sum(); n += okk.sum()
    res = dict(b=b, J=J, f=f, dmu=dmu, eps=eps, L=L, seed=seed, sweeps=sweeps, grown=float(np.median((H - H0)[inner])),
               fidelity=float(fid), n_pairs=int(tot), worst_layer_err=float(max(layer_err) if layer_err else np.nan),
               inplane_same=float(same / max(n, 1)), sec=time.time() - t0,
               rate_layers_per_sweep=float(np.median((H - H0)[inner]) / max(sweeps, 1)))
    return res


if __name__ == "__main__":
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "polytype", sys.argv[1] + ".jsonl")
    a2 = sys.argv[2]
    grid = json.load(open(a2)) if os.path.exists(a2) else json.loads(a2)
    done = set()
    if os.path.exists(out):
        for l in open(out):
            d = json.loads(l); done.add((d["b"], d["J"], d["f"], d["dmu"], d["eps"], d["seed"]))
    for g in grid:
        key = (g["b"], g["J"], g["f"], g["dmu"], g.get("eps", 0.0), g.get("seed", 0))
        if key in done: continue
        r = run(**g)
        open(out, "a").write(json.dumps(r) + "\n")
        print(f"b={r['b']} J={r['J']} f={r['f']} dmu={r['dmu']} eps={r['eps']} seed={r['seed']}: fid={r['fidelity']:.4f} "
              f"inplane={r['inplane_same']:.3f} rate={r['rate_layers_per_sweep']:.3g} sweeps={r['sweeps']} [{r['sec']:.0f}s]", flush=True)
    print("DONE", flush=True)
