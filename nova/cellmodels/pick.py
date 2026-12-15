"""Best 4-letter carrier sets: smallest solvation spread (max-min, in RT) per solvent, requiring >=3 different
donor classes (so metal readers can tell them apart). Uses letters/*.json + container-5 letters (smd/)."""
import json, glob, itertools
R = 8.314462618e-3; T = {"N2_77K": 77, "CH4_111K": 111, "C2H6_184K": 184, "CO2_250K": 250, "NH3_240K": 240, "S8_400K": 400}
L = {}
CLS = {"Me2S thioether": "soft", "Me2Se selenoether": "soft", "Me3P phosphine": "soft", "MeNC isonitrile": "soft",
       "MeSSMe disulfide": "soft", "MeSCN thiocyanate": "soft", "thiophene": "soft",
       "Me3N amine": "N", "pyridine": "N", "N-Me-imidazole": "N", "MeCN nitrile": "N", "oxazole": "N", "thiazole": "N",
       "Me2NCN cyanamide": "N", "Me2O ether": "O", "furan": "O", "acetone": "O", "Me2SO sulfoxide": "O",
       "tBu (none)": "none", "Me3As arsine": "soft", "Et2S thioether2": "soft", "THT tetrahydrothiophene": "soft",
       "Et2O ether2": "O", "THF": "O", "Et3N amine2": "N", "quinuclidine": "N", "Me2NEt amine3": "N", "MeOtBu ether3": "O",
       "cyclopentyl (none)": "none", "neopentane2 (none)": "none", "Me2PEt phosphine2": "soft", "Me3B borane (Lewis acid)": "acceptor"}
for f in glob.glob("letters/*.json"):
    d = json.load(open(f)); L[d["name"]] = (CLS[d["name"]], d["dG"])
old = {"isobutyl (a)": ("smd_L_a_isobutane", "none"), "Me-imidazole (b)": ("smd_L_b_4Me-imidazole", "N"),
       "thiol (s)": ("smd_L_s_methanethiol", "soft")}
for k, (f, c) in old.items(): L.setdefault(k, (c, json.load(open(f"smd/{f}.json"))["dG_smd_kJ"]))
out = {}
for s, t in T.items():
    RT = R * t; best = []
    for combo in itertools.combinations(L, 4):
        cls = {L[c][0] for c in combo}
        if len(cls) < 4: continue          # four different reader classes
        v = [L[c][1][s] for c in combo]; best.append(((max(v) - min(v)) / RT, combo))
    best.sort(); out[s] = best[:5]
    print(f"{s}: " + " | ".join(f"{sp:.1f}RT {', '.join(c)}" for sp, c in best[:3]))
json.dump(out, open("pick.json", "w"), indent=1)
