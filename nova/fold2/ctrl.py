"""Positive control (coordinator, 15 Dec): Moore-type oligo(m-phenylene ethynylene) 12-mer, acetonitrile, same
pipe2 settings (450 ps, 240 K weighting). One sequence, so it tests whether the sampler finds and reproduces a
fold (replicate similarity, i/i+6 helix contacts), not the sequence signal. Side chains: 2-methoxyethyl esters
instead of triethylene glycol esters (~300 instead of ~470 atoms; cost); 25 ps pieces keep stages under ~12 min."""
import os, sys, multiprocessing as mp, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pipe2 as pp
fs = pp.fs
fs.LET["t"] = ""
fs.FAM["mPE"] = lambda R: "[c:7]1cc(C(=O)OCCOC)cc(c1)[C:8]#[C:9]"
fs.ENDS["mPE"] = ("[H]", "[H]")
pp.PIECE_PS[12] = 25.0
pp.GAS_FALLBACK = True   # 21:20: ALPB snapshot opts of the mPE never converge; gas pre-opt then ALPB does
pp.NOPT = int(os.environ.get("CTRL_NOPT", "25"))   # 18:10 cut: 100 opts of 302 atoms took ~45 min per piece
pp.RES = os.path.join(pp.HERE, "res_ctrl")
NREP = int(os.environ.get("CTRL_NREP", "4"))
if __name__ == "__main__":
    os.makedirs(pp.RES, exist_ok=True); os.makedirs(pp.CK, exist_ok=True); os.makedirs(pp.WORK, exist_ok=True)
    T = [("mPE", 12, "acetonitrile", "t" * 12, r) for r in range(NREP)]
    T = [t for t in T if not os.path.exists(os.path.join(pp.RES, pp.tag(*t) + ".json"))]
    with mp.Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 4) as p:
        for tg, s in p.imap_unordered(pp.run, T, chunksize=1): print(time.strftime("%H:%M"), tg, s, flush=True)
