"""Extension (PROMPTS container 2, 'if time remains'): trace-water hydrolysis of every link, in all 8 solvents and in
three ionic-liquid-like continua (eps 10, 12, 15 at 298 K; PCM only, no explicit ions: stated limit).
  link + H2O -> prefix-OH + H-LG ; thiazyl: CN=S=NC + H2O -> CNS(=NC)O
dG0 with every species at 1 M (water as a 1 M solute); dG(1e-3 M water) = dG0 + RT ln(1000). Same composite as the
main table (B3LYP-D3BJ/TZVP + GFN2 RRHO + PCM(SVP)). In H2SO4/HF the water is really H3O+ (caveat, not modelled).
Usage: python ext.py xtb|dft|table   (dft: gas then PCM tasks, lock-shared between lanes)"""
import os, sys, json, math
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from reactions import SOLVENTS, GENERIC, THIAZYL
IL = {"IL_e10": ("O", 298.15, 10.0, None, None), "IL_e12": ("O", 298.15, 12.0, None, None),
      "IL_e15": ("O", 298.15, 15.0, None, None)}
REAL = list(SOLVENTS)
SOLVENTS.update(IL)
from claim import claim, release

def rxns():
    out = [(l, [m, "O"], [p + "O", lg]) for l, (m, p, lg) in GENERIC.items()]
    return out + [("thiazyl S=N", [THIAZYL, "O"], ["CNS(=NC)O"])]

def species():
    return sorted({x for _, r, p in rxns() for x in r + p})

if __name__ == "__main__":
    mode = sys.argv[1]; fails = 0
    if mode == "xtb":
        import run
        for smi in species():
            if "G_rrho" not in run.load(smi):
                smi_, st = run.safe_xtb(smi); print(smi, st, flush=True); fails += "FAILED" in str(st)
    elif mode == "dft":
        import dftqueue as D
        tasks = [("gas", s, None) for s in species()] + [("pcm", s, v) for v in REAL + list(IL) for s in species()]
        for kind, smi, sv in tasks:
            out = D.gas_path(smi) if kind == "gas" else D.pcm_path(smi, sv)
            if os.path.exists(out):
                continue
            if kind == "pcm" and not os.path.exists(D.gas_path(smi)):
                continue                       # gas still running in another lane; a later pass picks it up
            lk = claim(f"ext_{kind}_{D.sid(smi)}_{sv}")
            if lk is None:
                continue
            try:
                print(D.task_gas(smi) if kind == "gas" else D.task_pcm(smi, sv), flush=True)
            except Exception as e:
                fails += 1; print("FAIL", kind, smi, sv, repr(e)[:200], flush=True)
            finally:
                release(lk)
    else:
        import analyze as A
        res = {}
        for l, r, p in rxns():
            for sv in REAL + list(IL):
                gs = [A.G_solute(x, sv) for x in r + p]
                if None in gs:
                    continue
                T = SOLVENTS[sv][1]; d0 = sum(gs[len(r):]) - sum(gs[:len(r)])
                res.setdefault(l, {})[sv] = dict(dG0=round(d0, 1), dG_1e3M=round(d0 + A.R * T * math.log(1000), 1))
        json.dump(res, open(os.path.join(HERE, "ext_hydrolysis.json"), "w"), indent=1)
        print(f"{'link':22s}" + "".join(f"{s:>9s}" for s in REAL + list(IL)))
        for l, row in res.items():
            print(f"{l[:22]:22s}" + "".join(f"{row[s]['dG_1e3M']:9.0f}" if s in row else f"{'.':>9s}" for s in REAL + list(IL)))
    sys.exit(1 if fails else 0)
