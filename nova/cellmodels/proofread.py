"""Can proofreading replace raw letter discrimination? Hopfield kinetic proofreading with n extra discard stages:
e = 3 exp(-(n+1) ddG/RT) in the ideal limit. Each stage burns about one activated monomer per letter (cost >= ddG + RT ln 10,
so that discarding is mostly one-way), on top of the link drive from copycycle. Target e from copycycle (10 % mutant copies)."""
import math
from copycycle import req
R = 8.314462618e-3
print(f"{'T':>4s} {'L':>6s} {'n':>2s} {'ddG per stage':>13s} {'extra cost/link':>15s} {'total drive/link':>16s}")
for T in (184, 240):
    for L in (2000, 4000, 16000):
        q = req(T, L); RT = R * T; need = q["ddG_min"]
        for n in (0, 1, 2):
            dd = need / (n + 1); extra = n * (dd + RT * math.log(10))
            print(f"{T:4d} {L:6d} {n:2d} {dd:13.1f} {extra:15.1f} {q['drive_min_per_link'] + extra:16.1f}")
