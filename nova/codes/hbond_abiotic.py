"""Same screen, but only with recognition groups that have plausible abiotic
sources on the candidate worlds (amides, ureas, triazines from HCN/cyanamide,
imidazole, aminopyridine, cyanuric acid).  No N-oxides or phosphine oxides."""
import math, json
import hbond as H
D = ["N-methylacetamide", "methylurea", "melamine", "cyanuric acid", "imidazole", "2-aminopyridine"]
A = ["N-methylacetamide", "methylurea", "melamine", "pyridine", "imidazole", "acetamidine", "2-aminopyridine"]
NEUT_D = ["N-methylacetamide", "methylurea", "melamine", "imidazole", "2-aminopyridine"]
WEAK_A = ["N-methylacetamide", "methylurea"]
rules = {"liquid NH3": (NEUT_D, A), "ethylenediamine": (NEUT_D, A), "hydrazine": (NEUT_D, A),
         "HF": (D, []), "H2SO4": (D, []), "SO2": (D, WEAK_A), "liquid CO2": (D, WEAK_A + ["pyridine", "melamine"]),
         "liquid sulfur (S8)": (["N-methylacetamide", "methylurea", "cyanuric acid"], WEAK_A)}
out = {}
for s, (sv, T, _, _) in H.SOLV.items():
    d_, a_ = rules.get(s, (D, A))
    if not a_:
        print(f"{s:20s} none"); continue
    c, d, a = min((H.contact(x, y, sv), x, y) for x in d_ for y in a_)
    e2, e4 = (math.exp(3*c/(H.R*T)), math.exp(2*c/(H.R*T))) if c < 0 else (1, 1)
    out[s] = dict(contact=c, err_binary=e2, err_quaternary=e4, donor=d, acceptor=a)
    print(f"{s:20s} c {c:6.1f}  bin {e2:8.1e}  quat {e4:8.1e}  {d} . {a}")
json.dump(out, open("hbond_abiotic.json", "w"), indent=1)
