"""Extra readout worker: non-Fe jobs in reverse order, skipping finished ones and any whose work dir exists
(started by another worker)."""
import os, readout as R
for j in reversed([x for x in R.jobs() if ":Fe:" not in x]):
    fn = os.path.join(R.OUT, j.replace(":", "_") + ".json"); wd = os.path.join(R.OUT, "w_" + j.replace(":", "_"))
    if os.path.exists(fn) or os.path.exists(wd): continue
    try: R.species(j)
    except Exception as ex: print(f"{j}: FAILED {ex!r}", flush=True)
print("ALLDONE", flush=True)
