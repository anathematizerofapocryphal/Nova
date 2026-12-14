"""Backbone-linkage solvolysis screen: species and reactions.

Each reaction is  linkage + H-Z(solvent)  ->  products.
Solvent conditions: T (K), dielectric eps, vapour pressure Pvap (bar) at T.
"""

SOLVENTS = {
    # name: (formula SMILES of H-Z, T, eps, Pvap_bar, Z-group SMILES)
    "H2O":  ("O",     298.15, 78.4, 0.0317, "O"),
    "NH3":  ("N",     240.0,  22.4, 1.03,   "N"),
    "HF":   ("F",     273.15, 84.0, 0.48,   "F"),
    "H2S":  ("S",     200.0,  9.3,  0.51,   "S"),
    "MeOH": ("CO",    298.15, 32.7, 0.169,  "OC"),
    "HCN":  ("C#N",   280.0,  115., 0.51,   "C#N"),
    "N2H4": ("NN",    298.15, 51.7, 0.0192, "NN"),
}

PREFIX = {
    "acyl": "CC(=O)",
    "silyl": "C[Si](C)(C)",
    "boryl": "CB(C)",
    "sulfonyl": "CS(=O)(=O)",
    "phosphoryl": "COP(=O)(OC)",
    "methyl": "C",
    "sulfenyl": "CS",
}

# generic linkages: (smiles, prefix-kind that takes Z, leaving group smiles)
GENERIC = {
    "amide (C(O)-N)":            ("CC(=O)NC", "acyl", "CN"),
    "ester (C(O)-O)":            ("CC(=O)OC", "acyl", "CO"),
    "thioester (C(O)-S)":        ("CC(=O)SC", "acyl", "CS"),
    "siloxane (Si-O-Si)":        ("C[Si](C)(C)O[Si](C)(C)C", "silyl", "C[Si](C)(C)O"),
    "silazane (Si-N-Si)":        ("C[Si](C)(C)N[Si](C)(C)C", "silyl", "C[Si](C)(C)N"),
    "disilane (Si-Si)":          ("C[Si](C)(C)[Si](C)(C)C", "silyl", "C[SiH](C)C"),
    "aminoborane (B-N)":         ("CB(C)NC", "boryl", "CN"),
    "borinate ester (B-O)":      ("CB(C)OC", "boryl", "CO"),
    "sulfonamide (SO2-N)":       ("CS(=O)(=O)NC", "sulfonyl", "CN"),
    "sulfenamide (S-N)":         ("CSNC", "sulfenyl", "CN"),
    "phosphotriester (P-O-C)":   ("COP(=O)(OC)OC", "phosphoryl", "CO"),
    "phosphoramidate (P-N)":     ("COP(=O)(OC)NC", "phosphoryl", "CN"),
    "pyrophosphate (P-O-P)":     ("COP(=O)(OC)OP(=O)(OC)OC", "phosphoryl", "COP(=O)(OC)O"),
    "ether (C-O-C)":             ("COC", "methyl", "CO"),
    "amine (C-N-C)":             ("CNC", "methyl", "CN"),
}

# special linkages: per-solvent explicit products
SPECIAL = {
    "imine (C=N)": ("CC=NC", {
        "H2O": ["CC=O", "CN"], "NH3": ["CC=N", "CN"], "N2H4": ["CC=NN", "CN"],
        "H2S": ["CC=S", "CN"], "HCN": ["CC(C#N)NC"], "MeOH": ["CC(OC)NC"],
        "HF": ["CC(F)NC"]}),
    "amidine (C(=N)-N)": ("CC(=N)NC", {
        "H2O": ["CC(N)=O", "CN"], "NH3": ["CC(=N)N", "CN"], "N2H4": ["CC(=N)NN", "CN"],
        "H2S": ["CC(N)=S", "CN"], "MeOH": ["CC(=N)OC", "CN"]}),
    "phosphazene (P=N)": ("COP(OC)(OC)=NC", {
        "H2O": ["COP(=O)(OC)OC", "CN"], "H2S": ["COP(=S)(OC)OC", "CN"],
        "NH3": ["COP(OC)(OC)=N", "CN"], "N2H4": ["COP(OC)(OC)=NN", "CN"]}),
}


def reactions():
    out = []  # (linkage, solvent, reactants, products)
    for sname, (hz, T, eps, pv, z) in SOLVENTS.items():
        for lname, (smi, pk, lg) in GENERIC.items():
            out.append((lname, sname, [smi], [PREFIX[pk] + z, lg]))
        for lname, (smi, prods) in SPECIAL.items():
            if sname in prods:
                out.append((lname, sname, [smi], prods[sname]))
    return out


def species():
    s = set()
    for _, sname, r, p in reactions():
        s.update(r)
        s.update(p)
    for sname, v in SOLVENTS.items():
        s.add(v[0])
    return sorted(s)


if __name__ == "__main__":
    print(len(reactions()), "reactions,", len(species()), "species")
