import json, glob, sys
R=[json.load(open(f)) for f in glob.glob("work_guess/*/res.json")]; print(len(R),"results,",sum(r["ok"] for r in R),"validated")
err={}
for r in sorted(R,key=lambda r:(r["name"],not r["ok"],r.get("xtb_barrier_kJ") or 9e9)):
    if r.get("error"): err[(r["name"],r["error"][:60])]=err.get((r["name"],r["error"][:60]),0)+1; continue
    print(r["name"],int(r["angle0"]),r["seed"],"OK" if r["ok"] else "--",r["imag"][:3],[tuple(e[:3]) for e in r["ends"]],"ang",r["angle"],"NuX",r["NuX"],"XL",r["XL"],"relay",r["relay"],"Ea",r["xtb_barrier_kJ"])
for k,v in err.items(): print(v,"x",*k)
