"""Non-electrostatic solvation that the PCM leaves out (solvent dispersion lost + cavity regained when two groups join).
GFN2-ALPB(hexane, 298 K) at the gas geometries. loss = Gsolv(A-B) - Gsolv(A) - Gsolv(B), nonpolar part (everything except Gelec).
Hexane at 298 K stands in for CH4/C2H6/N2: no xTB parameters exist for those. Writes alpb/gsolv.json."""
import os, re, json, subprocess, tempfile, numpy as np, val_mp2 as V, dative_window as W, dative_bulky as DB
XTB = W.Dv.XTB; H = 2625.4996; f = "alpb/gsolv.json"; C = json.load(open(f)) if os.path.exists(f) else {}
D = W.load((DB.OUT,)); names = [n for n in D if n != "Al2Me6"]
for n in names:
    if n in C: continue
    at = V.rx(n)
    with tempfile.TemporaryDirectory() as t:
        open(t + "/m.xyz", "w").write(f"{len(at)}\n\n" + "".join("%s %f %f %f\n" % (s, *x) for s, x in at))
        o = subprocess.run(["bash", "-c", f"ulimit -s unlimited; {XTB} m.xyz --alpb hexane"], cwd=t, capture_output=True, text=True).stdout
    g = lambda k: float(re.findall(rf"-> {k}\s+(-?\d+\.\d+)", o)[-1]) * H
    try: C[n] = dict(Gsolv=g("Gsolv"), Gelec=g("Gelec"), Gsasa=g("Gsasa"), Ghb=g("Ghb"), Gshift=g("Gshift"))
    except IndexError: print("no ALPB output for", n); continue
json.dump(C, open(f, "w"), indent=1)
print("check vs Abraham log L16 (hexadecane, 298 K, from memory): ")
for n, L in dict(SMe2=2.24, MeCN=1.74, NMe3=1.62, THF=2.64, OEt2=2.02, py=3.02, NEt3=3.04).items():
    if n in C: print(f"  {n:5s} ALPB {C[n]['Gsolv']:6.1f}   exp {-5.708 * L:6.1f} kJ/mol")
