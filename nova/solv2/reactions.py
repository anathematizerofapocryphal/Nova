"""WS2 link survival across solvents (no NH3: container 0).  Each reaction consumes ONE solvent molecule
(pure liquid, activity 1 via Pvap); all other species 1 M.  Protic: X-Y + H-Z -> X-Z + H-Y.
Aprotic CO2/SO2: insertion into N-H and backbone bonds, metathesis, Lewis adducts."""

SOLVENTS = {
    # name: (H-Z / solvent SMILES, T K, eps, Pvap bar at T, Z-group SMILES attached by first atom)
    "H2SO4": ("OS(=O)(=O)O", 298.15, 100.0, 1e-9, "OS(=O)(=O)O"),   # Pvap of 100% H2SO4 ~1e-10..1e-8 bar (+-6 kJ)
    "HF":    ("F",           273.15, 84.0, 0.48,  "F"),
    "H2S":   ("S",           200.0,  9.3,  0.51,  "S"),
    "HCN":   ("C#N",         280.0,  115., 0.51,  "C#N"),
    "HCONH2": ("NC=O",       298.15, 109., 8e-5,  "NC=O"),
    "N2H4":  ("NN",          298.15, 51.7, 0.0192, "NN"),
    "SO2":   ("O=S=O",       240.0,  17.0, 0.34,  None),
    "CO2":   ("O=C=O",       240.0,  1.5,  12.8,  None),
}
PROTIC = ["H2SO4", "HF", "H2S", "HCN", "HCONH2", "N2H4"]

# link: (model, prefix that takes Z, leaving H-Y)
GENERIC = {
    "aminoborane B-N":     ("CNB(C)C",              "CB(C)",         "CN"),
    "phosphoramidate P-N": ("CP(=O)(OC)NC",         "CP(=O)(OC)",    "CN"),
    "phosphazene P=N-P":   ("CP(C)(C)=NP(C)(C)=NC", "CP(C)(=NC)",    "CP(C)(C)=N"),
    "sulfamide S-N":       ("CNS(=O)(=O)NC",        "CNS(=O)(=O)",   "CN"),
    "phosphoramidate P-O-C": ("CP(=O)(NC)OC",       "CP(=O)(NC)",    "CO"),
    "amide (control)":     ("CC(=O)NC",             "CC(=O)",        "CN"),
    "urea (control)":      ("CNC(=O)NC",            "CNC(=O)",       "CN"),
}
THIAZYL = "CN=S=NC"   # sulfur diimide model of the thiazyl S=N link; protic step = H-Z addition across S=N

APROTIC = {  # (link, solvent, reactant, [products], label)
 "CO2": [
  ("aminoborane B-N", "CNB(C)C", ["CB(C)OC(=O)NC"], "insert B-N"),
  ("aminoborane B-N", "CNB(C)C", ["CB(C)N(C)C(=O)O"], "carbamic N-H"),
  ("phosphoramidate P-N", "CP(=O)(OC)NC", ["CP(=O)(OC)OC(=O)NC"], "insert P-N"),
  ("phosphoramidate P-N", "CP(=O)(OC)NC", ["CP(=O)(OC)N(C)C(=O)O"], "carbamic N-H"),
  ("phosphoramidate P-O-C", "CP(=O)(NC)OC", ["CP(=O)(NC)OC(=O)OC"], "insert P-O"),
  ("phosphazene P=N-P", "CP(C)(C)=NP(C)(C)=NC", ["CP(C)(C)=NP(C)(C)=O", "CN=C=O"], "aza-Wittig"),
  ("sulfamide S-N", "CNS(=O)(=O)NC", ["CN(C(=O)O)S(=O)(=O)NC"], "carbamic N-H"),
  ("thiazyl S=N", "CN=S=NC", ["CN=S=O", "CN=C=O"], "metathesis"),
  ("amide (control)", "CC(=O)NC", ["CC(=O)N(C)C(=O)O"], "carbamic N-H"),
  ("urea (control)", "CNC(=O)NC", ["CN(C(=O)O)C(=O)NC"], "carbamic N-H"),
  ("ref MeNH2", "CN", ["CNC(=O)O"], "carbamic N-H"),
 ],
 "SO2": [
  ("aminoborane B-N", "CNB(C)C", ["CB(C)OS(=O)NC"], "insert B-N"),
  ("aminoborane B-N", "CNB(C)C", ["CB(C)[NH+](C)[S-](=O)=O"], "Lewis adduct N"),
  ("phosphoramidate P-N", "CP(=O)(OC)NC", ["CP(=O)(OC)OS(=O)NC"], "insert P-N"),
  ("phosphoramidate P-N", "CP(=O)(OC)NC", ["CP(=O)(OC)N(C)S(=O)O"], "N-H insert"),
  ("phosphoramidate P-O-C", "CP(=O)(NC)OC", ["CP(=O)(NC)OS(=O)OC"], "insert P-O"),
  ("phosphazene P=N-P", "CP(C)(C)=NP(C)(C)=NC", ["CP(C)(C)=NP(C)(C)=O", "CN=S=O"], "metathesis"),
  ("phosphazene P=N-P", "CP(C)(C)=NP(C)(C)=NC", ["CP(C)(C)=NP(C)(C)=[N+](C)[S-](=O)=O"], "Lewis adduct N"),
  ("sulfamide S-N", "CNS(=O)(=O)NC", ["CNS(=O)(=O)OS(=O)NC"], "insert S-N"),
  ("thiazyl S=N", "CN=S=NC", ["CN=S=O", "CN=S=O"], "metathesis"),
  ("amide (control)", "CC(=O)NC", ["CC(=O)N(C)S(=O)O"], "N-H insert"),
  ("urea (control)", "CNC(=O)NC", ["CN(S(=O)O)C(=O)NC"], "N-H insert"),
  ("ref Me3N", "CN(C)C", ["C[N+](C)(C)[S-](=O)=O"], "Lewis adduct N"),
 ],
}


def reactions():
    """(link label, solvent, reactants, products); solvent itself is implicit (one consumed)."""
    out = []
    for s in PROTIC:
        z = SOLVENTS[s][4]
        for l, (smi, pk, lg) in GENERIC.items():
            out.append((l, s, [smi], [pk + z, lg]))
        out.append(("thiazyl S=N", s, [THIAZYL], ["CNS(=NC)" + z]))
    for s, lst in APROTIC.items():
        for l, r, p, lab in lst:
            out.append((f"{l} [{lab}]", s, [r], p))
    return out


def species():
    s = set()
    for _, sname, r, p in reactions():
        s.update(r); s.update(p)
    for v in SOLVENTS.values():
        s.add(v[0])
    return sorted(s)


if __name__ == "__main__":
    from rdkit import Chem
    for x in species():
        assert Chem.MolFromSmiles(x) is not None, x
    print(len(reactions()), "reactions,", len(species()), "species")
