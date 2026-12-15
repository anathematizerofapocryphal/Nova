"""One-screen summary of ws9 results (GFN2 vs DFT dG, delta table) -> SUMMARY.md. Read this, not the logs."""
import os, json
H = os.path.dirname(os.path.abspath(__file__)); L = ["# ws9 sulfur summary (auto-generated)", ""]
g = {T: json.load(open(os.path.join(H, f"sref_{T}K.json")))["dG_kJmol"] for T in (400, 500) if os.path.exists(os.path.join(H, f"sref_{T}K.json"))}
dd = json.load(open(os.path.join(H, "dft_rxn.json"))) if os.path.exists(os.path.join(H, "dft_rxn.json")) else {}
L += ["| reaction | GFN2 400 K | DFT 400 K | GFN2 500 K | DFT 500 K |", "|---|---|---|---|---|"]
for r in g.get(400, {}):
    f = lambda d, T: d.get(f"dG_kJmol_{T}K", {}).get(r, "")
    L.append(f"| {r} | {g[400][r]} | {f(dd,400)} | {g.get(500,{}).get(r,'')} | {f(dd,500)} |")
import glob
md = sorted(glob.glob(os.path.join(H, "res_md", "*.json")))
if md:
    L += ["", "## Explicit S8 reactive MD (GFN2, 400 K; only barriers below ~60-70 kJ/mol are sampled)", "", "| job | ps | bonds broken | bonds formed to solute |", "|---|---|---|---|"]
    for f in md:
        r = json.load(open(f)); L.append(f"| {r['job']} | {r['ps']} | {', '.join(r['bonds_broken']) or '-'} | {', '.join(r['bonds_formed_to_solute']) or '-'} |")
sp = os.path.join(H, "sample.json")
if os.path.exists(sp):
    L += ["", "## Resampled amine/S8 cluster minima (lowest of 40 MD snapshots)", ""] + [f"- {r['name']}: {r['connectivity']}" for r in json.load(open(sp))]
p = os.path.join(H, "delta_srich.md")
if os.path.exists(p): L += ["", open(p).read()]
open(os.path.join(H, "SUMMARY.md"), "w").write("\n".join(L) + "\n")
