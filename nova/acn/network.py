"""Rule-based reaction network for a dry, reducing NH3 / H2S world, and a search for autocatalytic cores.

Food (always available): HCN, NH3, H2S, acetylene, cyanoacetylene, cyanamide.
Rules (all reversible; the reverse of every forward step is added):
  amidine      nitrile + N-H          -> amidine            R-C#N + H-N  -> R-C(=NH)-N
  thioamide    nitrile + S-H          -> thioimidate/thioamide
  strecker     imine C=N + HCN        -> alpha-aminonitrile (C-C bond)
  hcn_dimer    H-C#N + H-C#N          -> iminoacetonitrile  (and H-C#N + any C-H acid nitrile? no)
  michael      N-H/S-H + C#C-C#N      -> enamine/enethiol nitrile (also to C=C-C#N)
  ring5/ring6  intramolecular N-H + nitrile -> 5- or 6-ring amidine
Tautomers are merged (RDKit canonical tautomer).

Autocatalytic cores (Blokhuis, Lacoste & Nghe, PNAS 2020 criteria):
  a set of species M and reactions R such that every reaction in R has >= 1 reactant and >= 1 product in M
  (autonomy), and a flux v >= 0 on R makes every species in M with net production > 0, while every non-food
  species outside M has net production >= 0. Food species are free. Found by MILP (scipy), smallest first.
Outputs: species.json, reactions.json, cores.json.  Usage: python network.py [generations] [max_heavy]
"""
import json, itertools, os, sys
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
from rdkit.Chem.MolStandardize import rdMolStandardize
RDLogger.DisableLog("rdApp.*")

HERE = os.path.dirname(os.path.abspath(__file__))
FOOD = {"HCN": "C#N", "NH3": "N", "H2S": "S", "acetylene": "C#C", "cyanoacetylene": "C#CC#N", "cyanamide": "N#CN"}
RULES2 = {
    "amidine": "[C:1]#[N:2].[N;!H0;!$(N-[C,S]=[O,S]):3]>>[C:1](=[N:2])-[N:3]",
    "thioamide": "[C:1]#[N:2].[S;!H0:3]>>[C:1](=[N:2])-[S:3]",
    "strecker": "[C:1]=[N;!R:2].[C;H1:3]#[N:4]>>[C:1](-[C:3]#[N:4])-[N:2]",
    "hcn_dimer": "[C;H1;X2:1]#[N:2].[C;H1;X2:3]#[N:4]>>[C:1](=[N:2])-[C:3]#[N:4]",
    "michael_yne": "[N,S;!H0:5].[C:1]#[C:2]-[C:3]#[N:4]>>[*:5]-[C:1]=[C:2]-[C:3]#[N:4]",
    "michael_ene": "[N,S;!H0:5].[C:1]=[C:2]-[C:3]#[N:4]>>[*:5]-[C:1]-[C:2]-[C:3]#[N:4]",
}
RULES1 = {
    "ring5": "[N;!H0:1]-[*:5]~[*:6]-[C:2]#[N:3]>>[N:1]1-[*:5]~[*:6]-[C:2]-1=[N:3]",
    "ring6": "[N;!H0:1]-[*:5]~[*:6]~[*:7]-[C:2]#[N:3]>>[N:1]1-[*:5]~[*:6]~[*:7]-[C:2]-1=[N:3]",
}
TE = rdMolStandardize.TautomerEnumerator()
TE.SetMaxTautomers(64)


def canon(m):
    try:
        m = Chem.Mol(m)
        for a in m.GetAtoms():
            a.SetNoImplicit(False); a.SetNumExplicitHs(0); a.SetAtomMapNum(0)
        Chem.SanitizeMol(m)
        if any(a.GetFormalCharge() for a in m.GetAtoms()):
            return None
        if any(a.GetNumRadicalElectrons() for a in m.GetAtoms()):
            return None
        m = TE.Canonicalize(m)
        return Chem.MolToSmiles(m)
    except Exception:
        return None


def heavy(smi):
    return Chem.MolFromSmiles(smi).GetNumHeavyAtoms()


def generate(gens, max_heavy, max_species=4000):
    rx2 = {k: AllChem.ReactionFromSmarts(v) for k, v in RULES2.items()}
    rx1 = {k: AllChem.ReactionFromSmarts(v) for k, v in RULES1.items()}
    species = {canon(Chem.MolFromSmiles(s)): n for n, s in FOOD.items()}
    mols = {s: Chem.MolFromSmiles(s) for s in species}
    reactions = {}  # key (frozen reactants, frozen products) -> rule
    new = set(species)
    for g in range(gens):
        found = set()
        cur = list(mols)
        pairs = [(a, b) for a in cur for b in cur if (a in new or b in new)]
        for a, b in pairs:
            for name, rx in rx2.items():
                for ps in rx.RunReactants((mols[a], mols[b])):
                    p = canon(ps[0])
                    if p and heavy(p) <= max_heavy:
                        key = (tuple(sorted([a, b])), (p,))
                        reactions.setdefault(key, name); found.add(p)
        for a in cur:
            if a not in new:
                continue
            for name, rx in rx1.items():
                for ps in rx.RunReactants((mols[a],)):
                    p = canon(ps[0])
                    if p and p != a:
                        reactions.setdefault(((a,), (p,)), name); found.add(p)
        new = {p for p in found if p not in mols}
        for p in new:
            mols[p] = Chem.MolFromSmiles(p); species.setdefault(p, "")
        print(f"generation {g+1}: {len(mols)} species, {len(reactions)} reactions (+{len(new)} new)", flush=True)
        if len(mols) > max_species:
            print("species cap reached"); break
    # element balance check, drop anything unbalanced (shouldn't happen)
    def formula(smis):
        c = {}
        for s in smis:
            m = Chem.AddHs(Chem.MolFromSmiles(s))
            for a in m.GetAtoms():
                c[a.GetSymbol()] = c.get(a.GetSymbol(), 0) + 1
        return c
    good = {k: v for k, v in reactions.items() if formula(k[0]) == formula(k[1])}
    print(f"{len(reactions) - len(good)} unbalanced reactions dropped")
    return species, good


def find_cores(species, reactions, food, n_cores=50, max_core=8, time_limit=120):
    from scipy.optimize import milp, LinearConstraint, Bounds
    sp = sorted(species); idx = {s: i for i, s in enumerate(sp)}
    # irreversible directions
    rxs = []
    for (r, p), rule in reactions.items():
        rxs.append((r, p, rule, +1)); rxs.append((p, r, rule, -1))
    nS, nR = len(sp), len(rxs)
    S = np.zeros((nS, nR))
    for j, (r, p, _, _) in enumerate(rxs):
        for s in r: S[idx[s], j] -= 1
        for s in p: S[idx[s], j] += 1
    isfood = np.array([s in food for s in sp])
    VMAX, EPS = 100.0, 1.0
    # variables: v (nR, cont), z (nR, bin), y (nS, bin)
    nv = 2 * nR + nS
    cons, cores = [], []
    A, lb, ub = [], [], []
    def row():
        return np.zeros(nv)
    # v_j <= VMAX z_j
    for j in range(nR):
        a = row(); a[j] = 1; a[nR + j] = -VMAX; A.append(a); lb.append(-np.inf); ub.append(0)
        a = row(); a[j] = 1; a[nR + j] = -0.0; A.append(a); lb.append(0); ub.append(np.inf)
        # z_j <= v_j / small  (if used, flux at least 0.01)
        a = row(); a[j] = 1; a[nR + j] = -0.01; A.append(a); lb.append(0); ub.append(np.inf)
    # autonomy: z_j <= sum_{s in reactants} y_s ; z_j <= sum_{s in products} y_s
    for j, (r, p, _, _) in enumerate(rxs):
        for side in (r, p):
            a = row(); a[nR + j] = 1
            for s in side:
                if not isfood[idx[s]]:
                    a[2 * nR + idx[s]] -= 1
            A.append(a); lb.append(-np.inf); ub.append(0)
    # not both directions of the same reaction
    for j in range(0, nR, 2):
        a = row(); a[nR + j] = 1; a[nR + j + 1] = 1; A.append(a); lb.append(-np.inf); ub.append(1)
    # net production: core species >= EPS*y ; other non-food species >= 0
    for i in range(nS):
        if isfood[i]:
            continue
        a = row(); a[:nR] = S[i]; a[2 * nR + i] = -EPS; A.append(a); lb.append(0); ub.append(np.inf)
    # food can't be in the core; at least one core species; core size cap
    a = row(); a[2 * nR:] = 1; A.append(a); lb.append(1); ub.append(max_core)
    integrality = np.r_[np.zeros(nR), np.ones(nR), np.ones(nS)]
    lo = np.zeros(nv); hi = np.r_[np.full(nR, VMAX), np.ones(nR), np.where(isfood, 0, 1)]
    c = np.r_[np.zeros(nR), 0.001 * np.ones(nR), np.ones(nS)]  # smallest core, then fewest reactions
    for k in range(n_cores):
        res = milp(c, constraints=LinearConstraint(np.array(A), lb, ub), integrality=integrality,
                   bounds=Bounds(lo, hi), options={"time_limit": time_limit, "disp": False})
        if res.x is None:
            print(f"no more cores ({res.message})"); break
        y = res.x[2 * nR:] > 0.5; z = res.x[nR:2 * nR] > 0.5
        core = [sp[i] for i in np.where(y)[0]]
        used = [dict(reactants=list(rxs[j][0]), products=list(rxs[j][1]), rule=rxs[j][2], dir=rxs[j][3],
                     flux=float(res.x[j])) for j in np.where(z)[0]]
        cores.append(dict(core=core, reactions=used))
        print(f"core {k+1}: {core}  ({len(used)} reactions)", flush=True)
        # exclude this exact core set
        a = row(); a[2 * nR + np.where(y)[0]] = 1; A.append(a); lb.append(-np.inf); ub.append(int(y.sum()) - 1)
    return cores


if __name__ == "__main__":
    gens = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    mh = int(sys.argv[2]) if len(sys.argv) > 2 else 7
    species, reactions = generate(gens, mh)
    json.dump(species, open(os.path.join(HERE, "species.json"), "w"), indent=0)
    json.dump([dict(reactants=list(k[0]), products=list(k[1]), rule=v) for k, v in reactions.items()],
              open(os.path.join(HERE, "reactions.json"), "w"), indent=0)
    food = {canon(Chem.MolFromSmiles(s)) for s in FOOD.values()}
    cores = find_cores(species, reactions, food)
    json.dump(cores, open(os.path.join(HERE, "cores.json"), "w"), indent=1)
