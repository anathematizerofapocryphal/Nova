"""Container 8: mPE positive control rerun with the fixed sampler (pipe2.FRAME_CHECK, see diag8). Otherwise exactly
Container 1's ctrl.py (mPE 12-mer, acetonitrile, 25 ps pieces, 25 opts per piece, gas-phase fallback, 4 replicates).
Writes res_ctrl8/, ck8/. A replicate that fails is retried once by running this twice (q8.sh)."""
import os, sys, time, multiprocessing as mp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ctrl, pipe2 as pp
pp.FRAME_CHECK = True; pp.RES = os.path.join(pp.HERE, "res_ctrl8"); pp.CK = os.path.join(pp.HERE, "ck8")
pp.WORK = pp.WORK.replace("f2work2", "f2work8")
if __name__ == "__main__":
    for d in (pp.RES, pp.CK, pp.WORK): os.makedirs(d, exist_ok=True)
    T = [("mPE", 12, "acetonitrile", "t" * 12, r) for r in range(ctrl.NREP)]
    T = [t for t in T if not os.path.exists(os.path.join(pp.RES, pp.tag(*t) + ".json"))]
    with mp.Pool(4) as p:
        for tg, s in p.imap_unordered(pp.run, T, chunksize=1): print(time.strftime("%H:%M"), tg, s, flush=True)
