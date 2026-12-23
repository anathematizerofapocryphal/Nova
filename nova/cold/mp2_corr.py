"""CP-corrected DF-MP2/def2-TZVP correction for every dative adduct (validated: Me3N-BMe3 -2.5, Me3P-BMe3 +1.3 kJ/mol vs
Brown, where the B3LYP-D3 composite was -21.6 / -2.4). corr = dE_bind(CP-MP2) - dE_bind(B3LYP-D3, the composite's E_tz),
same GFN2 geometries. dative_window.py adds corr to dG_diss when cold/mp2corr/<pair>.json exists.
Caveat: MP2/TZVP BSSE is ~26 kJ/mol here; full CP at TZ tends to underbind a little; agreement with exp may be partly luck.
Resumable, mkdir claims; run several copies."""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import val_mp2 as V
OUT = os.path.join(HERE, "mp2corr"); os.makedirs(OUT, exist_ok=True)
DIRS = [V.DV, os.path.join(HERE, "dative_bulky")]


def J(name):
    for d in DIRS:
        f = os.path.join(d, name + ".json")
        if os.path.exists(f):
            return json.load(open(f))


def mono(name):
    f = os.path.join(OUT, "mono_" + name + ".json")
    if not os.path.exists(f):
        json.dump(V.energies(V.rx(name), b3=False), open(f + ".tmp", "w")); os.replace(f + ".tmp", f)
    return json.load(open(f))["mp2"]


def pairs():
    P = []
    for d in DIRS:
        if os.path.isdir(d):
            P += sorted(f[:-5] for f in os.listdir(d) if f.endswith(".json") and "-" in f)
    order = ["NMe3-BMe3", "PMe3-BMe3"]   # validated ones first are already done in val_mp2; still store them
    return sorted(P, key=lambda k: (k not in order, k))


if __name__ == "__main__":
    bad = False
    for k in (sys.argv[1:] or pairs()):     # python mp2_corr.py [pair ...]; exit 1 if any failed
        out = os.path.join(OUT, k + ".json"); lock = os.path.join(OUT, "claim_" + k)
        if os.path.exists(out):
            continue
        try:
            os.mkdir(lock)
        except FileExistsError:
            continue
        try:
            b, a = k.split("-", 1); el = "B" if a.startswith("B") else a[:2]
            AB = V.rx(k); ia = V.split(AB, el); ib = [i for i in range(len(AB)) if i not in ia]
            part = os.path.join(OUT, k + ".part"); C = json.load(open(part)) if os.path.exists(part) else {}   # each energy is kept across restarts
            def en(tag, atoms, **kw):
                if tag not in C:
                    C[tag] = V.energies(atoms, b3=False, **kw)["mp2"]; json.dump(C, open(part, "w"))
                return C[tag]
            Eab = en("ab", AB)
            Ea_f = en("a", [AB[i] for i in ia]); Eb_f = en("b", [AB[i] for i in ib])
            Ea_c = en("a_cp", AB, ghost=set(ib)); Eb_c = en("b_cp", AB, ghost=set(ia))
            bsse = (Ea_f - Ea_c + Eb_f - Eb_c) * V.H2KJ
            mp2 = (mono(a) + mono(b) - Eab) * V.H2KJ - bsse
            b3 = (J(a)["E_tz"] + J(b)["E_tz"] - J(k)["E_tz"]) * V.H2KJ
            json.dump(dict(pair=k, dE_mp2_cp=mp2, bsse=bsse, dE_b3=b3, corr=mp2 - b3, n_acid_atoms=len(ia)), open(out, "w"), indent=1); os.remove(part)
            print("done", k, round(mp2 - b3, 1), flush=True)
        except Exception as e:
            print("FAIL", k, repr(e), flush=True); bad = True
        finally:
            os.rmdir(lock)
    sys.exit(1 if bad else 0)
