"""Signal per family x length x solvent from res/*.json (Boltzmann 240 K weighted contact frequencies,
weighted Jaccard as in foldscreen/ens.py). Signal = mean same-seq replicate sim - mean different-seq sim."""
import json, glob, math, itertools, collections, sys
T = float(sys.argv[1]) if len(sys.argv) > 1 else 240.0
MODE = "E"   # E: Boltzmann on GFN-FF energy; G: on E + G_RRHO(240 K) (top-20 only, pipe2); U: unweighted
def freq(lo):
    if MODE == "U": w = [1.0] * len(lo)
    elif MODE == "G":
        lo = [x for x in lo if len(x) > 2 and x[2] is not None]
        g0 = min(x[0] + x[2] for x in lo); w = [math.exp(-(x[0] + x[2] - g0) / (0.0083145 * T)) for x in lo]
    else: w = [math.exp(-x[0] / (0.0083145 * T)) for x in lo]
    Z = sum(w); f = collections.Counter()
    for wi, (e, c, *_) in zip(w, lo):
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
    path = sys.argv[2] if len(sys.argv) > 2 else "res2"
    for MODE in ("E", "G", "U"):
      if MODE == "G" and path == "res": continue
      print(f"weighting {MODE} ({path})")
      print(f"{'family':16s} {'L':>3s} {'solvent':13s} nseq nrun  same  diff  signal  verdict")
      for key, ns, nr, a, d, s, v in table(path):
        print(f"{key[0]:16s} {key[1]:3d} {key[2]:13s} {ns:4d} {nr:4d}  {a:.2f}  {d:.2f}  {s:+.2f}   {v}")
