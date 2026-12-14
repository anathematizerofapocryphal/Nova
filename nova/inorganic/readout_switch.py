"""Release-switch readout worker (10 Dec ~00:30 UTC). Tests whether a bound letter can be made to let go:
(a) protonation by NH4+ (thiolate -> thiol on Cu/Zn, acetate -> acetic acid on Mg),
(b) redox: Cu(I) -> Cu(II) changes which letter is preferred.  Same method as readout.py; claims shared."""
import os, readout as R
PRIO = ["L:MeSH", "L:AcOH", "L:NH4+", "C:Cu:MeSH", "C:Mg:AcOH", "C:Zn:MeSH", "C:Cu:AcOH", "C:Mg:MeSH",
        "C:Cu2:NH3", "C:Cu2:MeS-", "C:Cu2:acetate", "C:Cu2:HS-"]
for j in PRIO:
    fn = os.path.join(R.OUT, j.replace(":", "_") + ".json")
    if os.path.exists(fn): continue
    try: os.mkdir(os.path.join(R.OUT, "claim_" + j.replace(":", "_")))
    except FileExistsError: continue
    try: R.species(j)
    except Exception as ex: print(f"{j}: FAILED {ex!r}", flush=True)
print("ALLDONE", flush=True)
