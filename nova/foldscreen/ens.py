"""Ensemble contact-frequency comparison: Boltzmann-weighted (T K) contact frequencies over the
'low' minima; similarity = 1 - mean |f_a - f_b| over contacts present in either (weighted Jaccard)."""
import json,glob,itertools,math,sys,collections
T=float(sys.argv[2]) if len(sys.argv)>2 else 240.0
def freq(r):
    lo=r.get("low");
    if not lo: return None
    w=[math.exp(-e/(0.0083145*T)) for e,_ in lo]; Z=sum(w); f=collections.Counter()
    for wi,(e,c) in zip(w,lo):
        for p in c: f[tuple(p)]+=wi/Z
    return f
def sim(a,b):
    k=set(a)|set(b)
    return sum(min(a[x],b[x]) for x in k)/sum(max(a[x],b[x]) for x in k) if k else 1.0
def load(tag):
    D=collections.defaultdict(list)
    for f in glob.glob(f"res/*{tag}.json"):
        for q,r in json.load(open(f)).items():
            v=freq(r)
            if v is not None: D[q].append(v)
    return D
def m(x): return (sum(x)/len(x), len(x)) if x else (float('nan'),0)
for tag in sys.argv[1].split(","):
    D=load(tag); rep=[sim(a,b) for v in D.values() for a,b in itertools.combinations(v,2)]
    unr=[sim(a,b) for p,q in itertools.combinations(D,2) for a in D[p] for b in D[q]]
    print(tag,"same-seq %.2f (n=%d)"%m(rep),"different-seq %.2f (n=%d)"%m(unr), {q:len(v) for q,v in D.items()})
