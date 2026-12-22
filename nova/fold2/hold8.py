"""Container 8 (22 Dec), PLAN_METHOD.md step 1: does the built mPE helix hold in unbiased GFN-FF MD?
4 vtight helices (gdiag8) x NP pieces of PPS ps, 298 K, ALPB acetonitrile, 1 fs, H mass 4, no SHAKE (diag8's settings).
The GFN-FF topology is written once per run from the optimised start and reused, so the potential stays the same.
Checkpoint after every piece in hold8_ck/ (rerun to resume). Per frame (0.25 ps): d6, i/i+6 contacts, bond check.
env: H8_NP, H8_PPS, H8_TAG (for a short test). Writes hold8<tag>.json and ~/WAKE."""
import os, sys, json, glob, gzip, shutil, time, multiprocessing as mp, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ctrl, pipe2 as pp
fs = pp.fs; NP = int(os.environ.get("H8_NP", 20)); PPS = float(os.environ.get("H8_PPS", 25)); TAG = os.environ.get("H8_TAG", "")
W = pp.WORK.replace("f2work2", "f2work8"); CK = os.path.join(pp.HERE, "hold8_ck" + TAG); OUT = os.path.join(pp.HERE, f"hold8{TAG}.json")
m, bb, _ = fs.build("mPE", "t" * 12); nat = m.GetNumAtoms(); ring = {r: a for r, a in bb[::3]}
def rd(L): return np.array([[float(v) for v in l.split()[1:4]] for l in L[2:2 + nat]])
def d6(X): return float(np.mean([np.linalg.norm(X[ring[i]] - X[ring[i + 6]]) for i in range(6)]))
def n6(X): return sum(1 for c in fs.contacts(X, bb, 12) if c[1] - c[0] == 6)
def one(src):
    name = os.path.basename(src); ck = os.path.join(CK, name); os.makedirs(ck, exist_ok=True); sf = os.path.join(ck, "state.json")
    st = json.load(open(sf)) if os.path.exists(sf) else {"name": name, "pieces": 0, "d6": [], "n6": [], "notes": [], "T": [], "end": None}
    if not st["pieces"]: shutil.copy(os.path.join(src, "xtbopt.xyz"), os.path.join(ck, "cur.xyz"))
    while st["pieces"] < NP and not st["end"]:
        d = os.path.join(W, "hold8" + TAG, name, f"p{st['pieces'] + 1}_{int(time.time())}"); os.makedirs(d)
        shutil.copy(os.path.join(ck, "cur.xyz"), d); rst = st["pieces"] > 0
        for f in ("gfnff_topo", "mdrestart") if rst else (): shutil.copy(os.path.join(ck, f), d)
        open(os.path.join(d, "md.inp"), "w").write(f"$md\n time={PPS}\n temp=298.15\n step=1.0\n shake=0\n hmass=4\n dump=250.0\n restart={'true' if rst else 'false'}\n$end\n")
        t0 = time.time(); pp.sh([pp.XTB, "cur.xyz", "--gfnff", "--alpb", "acetonitrile", "--input", "md.inp", "--md"], d, "md.log")
        log = open(os.path.join(d, "md.log")).read()
        note = "unstable" if "MD is unstable" in log else "thermostat" if "thermostating problem" in log else "ok"
        fr = pp.frames(os.path.join(d, "xtb.trj")) if os.path.exists(os.path.join(d, "xtb.trj")) else []
        fr = [x for x in fr if len(x) == nat + 2]; X = [rd(x) for x in fr]; ok = [bool(fs.topo_ok(m, x)) for x in X]
        nb = ok.index(False) if False in ok else len(ok)
        st["d6"] += [round(d6(x), 2) for x in X[:nb]]; st["n6"] += [n6(x) for x in X[:nb]]; st["notes"].append(note); st["pieces"] += 1
        st["T"].append([float(l.split()[5]) for l in log.split("\n") if len(l.split()) == 7 and l.split()[0].isdigit()][-1:])
        if nb < len(ok): st["end"] = f"bond check failed in piece {st['pieces']} at {nb * .25:.2f} ps"
        elif len(fr) < .95 * PPS / .25 or not os.path.exists(os.path.join(d, "mdrestart")): st["end"] = f"MD stopped early in piece {st['pieces']}: {len(fr)} frames, {note}"
        else:
            for f in ("gfnff_topo", "mdrestart"): shutil.copy(os.path.join(d, f), ck)
            open(os.path.join(ck, "cur.xyz"), "w").write("\n".join(fr[-1]) + "\n")
        json.dump(st, open(sf + ".t", "w")); os.replace(sf + ".t", sf)
        q = st["n6"][-int(PPS / .25):]; print(time.strftime("%H:%M"), name[:22], "piece", st["pieces"], "contacts", round(float(np.mean(q)), 2) if q else None,
              "d6", round(float(np.mean(st["d6"][-len(q):])), 2) if q else None, note, st["T"][-1], st["end"] or "", f"{(time.time() - t0) / 60:.1f} min", flush=True)
    return st
if __name__ == "__main__":
    os.environ["OPENBLAS_CORETYPE"] = "Haswell"
    S = sorted(glob.glob(os.path.join(W, "gdiag8", "helix_*"))); assert len(S) == 4, S
    with mp.Pool(4) as p: R = p.map(one, S, chunksize=1)
    for r in R:
        k = int(100 / .25); r["last100ps"] = {"n6": round(float(np.mean(r["n6"][-k:])), 2), "d6": round(float(np.mean(r["d6"][-k:])), 2)} if r["n6"] else None
        r["ps"] = len(r["n6"]) * .25
    L = [r["last100ps"]["n6"] for r in R if r["last100ps"] and not r["end"] and r["ps"] >= .95 * NP * PPS]
    v = "HOLDS" if sum(x >= 4 for x in L) >= 3 else "MELTS" if sum(x < 3 for x in L) >= 3 else "MIXED"
    json.dump({"verdict": v, "runs": R}, open(OUT, "w"), indent=0)
    open(os.path.expanduser("~/WAKE" + TAG), "w").write(time.strftime("%d.%H:%M") + f" hold8 done: {v} " + str([(r["name"][6:20], r["ps"], r["last100ps"], r["end"]) for r in R]) + "\n")
