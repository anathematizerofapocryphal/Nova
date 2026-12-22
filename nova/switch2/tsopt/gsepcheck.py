"""Can every queued job form its separated-reactant reference? One fresh process per job, exactly as tsrun.py runs it."""
import re, subprocess, sys
J = re.search(r'^JOBS="(.*)"$', open("../queue.sh").read(), re.M).group(1).split()
P = [(n, subprocess.Popen([sys.executable, "-c", f"import sys; sys.argv=['x']; import tsrun; print('G', round(tsrun.setup('{n}').separated_G('{n}'), 1), 'eps', tsrun.B.EPS_NH3)"],
     stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)) for n in J]
for n, p in P: print(n, next((l for l in p.communicate()[0].splitlines()[::-1] if l.startswith("G ")), "FAILED"))
