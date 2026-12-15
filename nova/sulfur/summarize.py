"""One-screen summary of ws9 results (GFN2 vs DFT dG, delta table) -> SUMMARY.md. Read this, not the logs."""
import os, json
H = os.path.dirname(os.path.abspath(__file__)); L = ["# ws9 sulfur summary (auto-generated)", ""]
g = {T: json.load(open(os.path.join(H, f"sref_{T}K.json")))["dG_kJmol"] for T in (400, 500) if os.path.exists(os.path.join(H, f"sref_{T}K.json"))}
dd = json.load(open(os.path.join(H, "dft_rxn.json"))) if os.path.exists(os.path.join(H, "dft_rxn.json")) else {}
L += ["| reaction | GFN2 400 K | DFT 400 K | GFN2 500 K | DFT 500 K |", "|---|---|---|---|---|"]
for r in g.get(400, {}):
    f = lambda d, T: d.get(f"dG_kJmol_{T}K", {}).get(r, "")
    L.append(f"| {r} | {g[400][r]} | {f(dd,400)} | {g.get(500,{}).get(r,'')} | {f(dd,500)} |")
p = os.path.join(H, "delta_srich.md")
if os.path.exists(p): L += ["", open(p).read()]
open(os.path.join(H, "SUMMARY.md"), "w").write("\n".join(L) + "\n")
