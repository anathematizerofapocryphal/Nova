"""Free energies of autocatalytic-core species and reactions in liquid NH3 (240 K) and H2S (200 K).

Same method as the link-survival screen (solvolysis/): GFN2-xTB conformers + RRHO, B3LYP-D3BJ/def2-TZVP gas,
IEF-PCM(B3LYP/def2-SVP) solvation, 1 M standard state; the solvent molecule itself (NH3 in NH3, H2S in H2S)
enters as pure liquid via its vapour pressure.  Results are cached in solvolysis/data like every other species.
Usage: python thermo.py <cores.json> [workers]     -> <cores>_thermo.json
"""
import json, os, sys
from concurrent.futures import ProcessPoolExecutor, as_completed
sys.path.insert(0, "/home/user/nova/solvolysis")
from run import run_xtb, load                                   # noqa: E402
from dftqueue import task_gas, task_pcm, gas_path, pcm_path     # noqa: E402
import analyze                                                  # noqa: E402

SOLV = {"NH3": "N", "H2S": "S"}


def prep(smi):
    try:
        load(smi)["G_rrho"]
    except Exception:
        run_xtb(smi)
    if not os.path.exists(gas_path(smi)):
        task_gas(smi)
    for s in SOLV:
        if not os.path.exists(pcm_path(smi, s)):
            task_pcm(smi, s)
    return smi


def G(smi, s):
    from rdkit import Chem
    if Chem.CanonSmiles(smi) == Chem.CanonSmiles(SOLV[s]):
        return analyze.G_solvent(s)
    return analyze.G_solute(smi, s)


if __name__ == "__main__":
    path = sys.argv[1]; nw = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    cores = json.load(open(path))
    smis = sorted({x for c in cores for r in c["reactions"] for x in r["reactants"] + r["products"]})
    print(f"{len(smis)} species", flush=True)
    with ProcessPoolExecutor(nw) as ex:
        for f in as_completed([ex.submit(prep, s) for s in smis]):
            try:
                print("done", f.result(), flush=True)
            except Exception as e:
                print("FAILED", e, flush=True)
    out = []
    for c in cores:
        rec = {"core": c["core"], "steps": []}
        for s in SOLV:
            tot = 0.0
            for r in c["reactions"]:
                try:
                    dg = sum(G(x, s) for x in r["products"]) - sum(G(x, s) for x in r["reactants"])
                except TypeError:
                    dg = None
                r.setdefault("dG", {})[s] = dg
                if dg is not None:
                    tot += r["flux"] * dg
            rec[f"flux_weighted_dG_{s}"] = tot
        rec["steps"] = c["reactions"]
        out.append(rec)
    json.dump(out, open(path.replace(".json", "_thermo.json"), "w"), indent=1)
    for rec in out:
        print("CORE", rec["core"])
        for r in rec["steps"]:
            print("   %-11s %s -> %s   NH3 %s  H2S %s" % (r["rule"], " + ".join(r["reactants"]), " + ".join(r["products"]),
                  *[f"{r['dG'][s]:+.0f}" if r["dG"][s] is not None else "." for s in SOLV]))
        print("   flux-weighted total: NH3 %+.0f, H2S %+.0f kJ/mol" % (rec["flux_weighted_dG_NH3"], rec["flux_weighted_dG_H2S"]))
