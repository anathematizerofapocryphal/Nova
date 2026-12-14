"""Long-run readout worker (10 Dec): every remaining readout job incl. Fe and the switch set, with claims."""
import os, shutil, readout as R
SW = ["C:Cu2:NH3", "C:Cu2:MeS-", "C:Cu2:acetate", "C:Cu2:HS-", "C:Cu:AcOH", "C:Mg:MeSH"]
NEW = [f"L:{l}" for l in R.NEWL] + [f"C:{M}:{l}" for l in R.NEWL for M in R.NEWM]   # 15 Dec carrier letters
for j in R.jobs() + SW + [f"C:Cu2:{l}" for l in R.ORDER_L] + NEW:
    fn = os.path.join(R.OUT, j.replace(":", "_") + ".json")
    if os.path.exists(fn): continue
    try: os.mkdir(os.path.join(R.OUT, "claim_" + j.replace(":", "_")))
    except FileExistsError: continue
    try: R.species(j); shutil.rmtree(os.path.join(R.OUT, "w_" + j.replace(":", "_")), ignore_errors=True)
    except Exception as ex: print(f"{j}: FAILED {ex!r}", flush=True)
print("ALLDONE", flush=True)
