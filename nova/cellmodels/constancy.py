"""A4 property constancy (carrier) vs property spread (protein), from SMD solvation free energies (container 5,
B3LYP/def2-SVP SMD, letters as capped side groups; backbone unit = monomer - letter a). Proxy: solvation decides
solubility, partition and interface binding, which scale as exp(-dG/RT). A carrier needs single-letter changes
<~ RT; a protein needs the opposite. Additivity is assumed (no context effects)."""
import json, itertools, numpy as np
R = 8.314462618e-3
T = {"N2_77K": 77, "CH4_111K": 111, "C2H6_184K": 184, "CO2_250K": 250, "NH3_240K": 240, "S8_400K": 400}
LET = {"a": "L_a_isobutane", "p": "L_p_acetonitrile", "b": "L_b_4Me-imidazole", "s": "L_s_methanethiol"}
MONO = ["aminoborane", "phosphazene", "phosphoramidate"]
D = {k: json.load(open(f"smd/smd_{v}.json"))["dG_smd_kJ"] for k, v in LET.items()}
M = {f: json.load(open(f"smd/smd_mono_{f}.json"))["dG_smd_kJ"] for f in MONO}
out = {}
print(f"{'solvent':9s} {'letters a/p/b/s kJ':24s} {'worst 1-swap':>12s} {'SD(L=100)':>9s}  backbone/unit kJ (BN, PN=, PA)   pairs within 1 RT")
for s, t in T.items():
    RT = R * t; g = {k: D[k][s] for k in LET}; v = np.array(list(g.values()))
    worst = (v.max() - v.min()) / RT; sd100 = v.std() * 10 / RT
    bb = {f: M[f][s] - g["a"] for f in MONO}
    pairs = [a + b for a, b in itertools.combinations(LET, 2) if abs(g[a] - g[b]) < RT]
    out[s] = dict(T=t, letters=g, worst_swap_RT=worst, sd_L100_RT=sd100, backbone_unit=bb, pairs_1RT=pairs)
    print(f"{s:9s} {'/'.join(f'{x:.0f}' for x in v):24s} {worst:10.1f}RT {sd100:7.0f}RT  "
          f"{' '.join(f'{x:6.1f}' for x in bb.values())}            {' '.join(pairs) or '-'}")
json.dump(out, open("constancy.json", "w"), indent=1)
