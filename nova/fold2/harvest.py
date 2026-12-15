"""Save progress from killed CREST runs (15 Dec): every complete CREST MTD trajectory (75 ps, 100 fs dump) of a task
becomes a finished pipe2 MD piece (subsampled to 200 fs), in order. The next pipe2 piece starts from the last frame
with fresh velocities. The bias settings of harvested pieces are CREST's own (recorded in state.json).
usage: python harvest.py <crest work dir>..."""
import os, sys, json, shutil
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pipe2 import CK, WORK, frames
for d in sys.argv[1:]:
    tg = os.path.basename(d.rstrip("/")); ck = os.path.join(CK, tg); wd = os.path.join(WORK, tg)
    os.makedirs(ck, exist_ok=True); os.makedirs(wd, exist_ok=True)
    got = []
    for j in range(1, 20):
        f = os.path.join(d, "MDFILES", f"crest_{j}.trj")
        if not os.path.exists(f): break
        fr = frames(f)
        if len(fr) < 740: continue                      # incomplete MTD: dropped
        got.append(fr[1::2])
    if not got: print(tg, "nothing complete"); continue
    for k, fr in enumerate(got, 1):
        open(os.path.join(wd, f"piece_{k}.trj"), "w").write("\n".join("\n".join(x) for x in fr) + "\n")
    open(os.path.join(ck, "cur.xyz"), "w").write("\n".join(got[-1][-1]) + "\n")
    json.dump({"md": len(got), "opt": 0, "init_tries": "crest", "pps": [75.0] * len(got), "harvested_crest_mtd": len(got)},
              open(os.path.join(ck, "state.json"), "w"))
    print(tg, "harvested", len(got), "pieces")
