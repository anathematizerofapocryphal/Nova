"""Priority readout worker (22:20 UTC): the Mg/Al/Ca contrasts first (hard ions vs the soft Cu/Zn already done),
then the rest. Jobs are claimed atomically with readout/claim_<job> dirs, so any number of these can run."""
import os, readout as R
PRIO = ["C:Mg:acetate", "C:Al:acetate", "C:Mg:MeS-", "C:Al:MeS-", "C:Mg:imidazole", "C:Al:imidazole",
        "C:Mg:HS-", "C:Al:HS-", "C:Ca:NH3", "C:Ca:acetate", "C:Ca:MeS-", "C:Ca:HS-", "C:Ca:imidazole"]
rest = [x for x in R.jobs() if ":Fe:" not in x and x not in PRIO]
for j in PRIO + rest:
    fn = os.path.join(R.OUT, j.replace(":", "_") + ".json")
    if os.path.exists(fn): continue
    try: os.mkdir(os.path.join(R.OUT, "claim_" + j.replace(":", "_")))
    except FileExistsError: continue
    try: R.species(j)
    except Exception as ex: print(f"{j}: FAILED {ex!r}", flush=True)
print("ALLDONE", flush=True)
