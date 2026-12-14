"""Signal per family x length x solvent from res/*.json (Boltzmann 240 K weighted contact frequencies,
weighted Jaccard as in foldscreen/ens.py). Signal = mean same-seq replicate sim - mean different-seq sim."""
import json, glob, math, itertools, collections, sys
T = float(sys.argv[1]) if len(sys.argv) > 1 else 240.0
def freq(lo):
    w = [math.exp(-e / (0.0083145 * T)) for e, _ in lo]; Z = sum(w); f = collections.Counter()
    for wi, (e, c) in zip(w, lo):
        for p in c: f[tuple(p)] += wi / Z
    return f
def sim(a, b):
    k = set(a) | set(b)
    return sum(min(a[x], b[x]) for x in k) / sum(max(a[x], b[x]) for x in k) if k else 1.0
def mean(x): return sum(x) / len(x) if x else float("nan")
def table(path="res"):
    G = collections.defaultdict(lambda: collections.defaultdict(list))
    for f in glob.glob(path + "/*.json"):
        r = json.load(open(f)); G[(r["fam"], r["L"], r["solv"])][r["seq"]].append(freq(r["low"]))
    rows = []
    for key in sorted(G):
        D = G[key]
        rep = [sim(a, b) for v in D.values() for a, b in itertools.combinations(v, 2)]
        dif = [sim(a, b) for p, q in itertools.combinations(D, 2) for a in D[p] for b in D[q]]
        s = mean(rep) - mean(dif); full = sum(len(v) >= 2 for v in D.values())
        v = "" if full < 4 else ("CLEAR+" if s > 0.15 else "CLEAR-" if s < 0.05 else "ambiguous")
        rows.append((key, len(D), sum(map(len, D.values())), mean(rep), mean(dif), s, v))
    return rows
if __name__ == "__main__":
    print(f"{'family':16s} {'L':>3s} {'solvent':13s} nseq nrun  same  diff  signal  verdict")
    for key, ns, nr, a, d, s, v in table():
        print(f"{key[0]:16s} {key[1]:3d} {key[2]:13s} {ns:4d} {nr:4d}  {a:.2f}  {d:.2f}  {s:+.2f}   {v}")
