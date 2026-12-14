"""Rank foldscreen families. Per (family, solvent, tag): n sequences; median fold population at 300 K
(Boltzmann weight of the global fold among unique minima found); compact fraction (global fold has >= 4
long-range contacts); median gap (kJ/mol); distinct folds / n (Jaccard < 0.3 clustering); mean pairwise
contact-map distance between sequences (sequence sensitivity); replicate agreement where FS_REP runs exist.
Composite score S = median(pop300 * compact) * mean pair distance * min(1, gap/20 kJ/mol): high only if folds are
populated, compact, FIRMLY held AND change with sequence (firmness factor added 22:50 after ester ranked first
with an 8 kJ/mol gap). Potential energies only: every family's foldedness is overstated; use for ranking."""
import json, glob, os, itertools, re, sys
import numpy as np
def J(A, B):
    A, B = frozenset(map(tuple, A)), frozenset(map(tuple, B))
    return 0.0 if not A and not B else 1 - len(A & B) / len(A | B)
groups = {}
for f in sorted(glob.glob("res/*.json")):
    b = os.path.basename(f)[:-5]
    m = re.match(r"(.+?)_(acetonitrile|hexane|cs2|ch2cl2|acetone|toluene|dmso|methanol|water)_L(\d+)_s(\d+)(.*)", b)
    if not m: continue
    fam, solv, L, seed, tag = m.groups()
    rep = re.search(r"_r(\d+)$", tag); tag0 = re.sub(r"_r\d+$", "", tag)
    groups.setdefault((fam, solv, L, tag0), {})[int(rep.group(1)) if rep else 0] = json.load(open(f))
rows = []
for (fam, solv, L, tag), reps in groups.items():
    R = reps.get(0, {}); qs = list(R)
    if len(qs) < 2: continue
    pop = np.array([R[q].get("pop", {}).get("300", np.nan) for q in qs])
    comp = np.array([R[q]["n_contacts"] >= 4 for q in qs])
    gaps = [R[q]["gap_kJ"] for q in qs if R[q]["gap_kJ"] is not None]
    D = [J(R[a]["contacts"], R[b]["contacts"]) for a, b in itertools.combinations(qs, 2)]
    folds = []
    for q in qs:
        if not any(J(R[q]["contacts"], F) < 0.3 for F in folds): folds.append(R[q]["contacts"])
    agree = ""
    if 1 in reps:
        both = [q for q in qs if q in reps[1]]
        if both:
            ok = [J(R[q]["contacts"], reps[1][q]["contacts"]) < 0.3 for q in both]
            dE = [reps[1][q]["E"] - R[q]["E"] for q in both]
            agree = f"{sum(ok)}/{len(both)} same fold, dE(rep1-rep0) med {np.median(dE):+.1f}"
    g = np.median(gaps) if gaps else (20.0 if np.mean(D) < 0.2 else 0.0)   # no alternative fold found = rigid
    S = np.nanmedian(pop * comp) * np.mean(D) * min(1.0, g / 20.0)
    rows.append((S, fam, solv, L, tag, len(qs), np.nanmedian(pop), comp.mean(), np.median(gaps) if gaps else np.nan,
                 len(folds) / len(qs), np.mean(D), np.mean([R[q]["n_contacts"] for q in qs]), agree))
rows.sort(key=lambda r: -r[0])
print(f"{'family':22s} {'solvent':12s} L  tag        n  pop300 compact  gap  folds/n pairD contacts  S     replicate")
for S, fam, solv, L, tag, n, p, c, g, fn, d, nc, ag in rows:
    print(f"{fam:22s} {solv:12s} {L:2s} {tag or '-':9s} {n:2d}  {p:5.2f}  {c:5.2f}  {g:5.1f}  {fn:5.2f}  {d:5.2f}  {nc:5.1f}  {S:5.2f}  {ag}")
