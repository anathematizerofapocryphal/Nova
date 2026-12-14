"""Explicit nova-cell network: which catalysts must the carrier encode, how long is the genome, and what does that
demand of the chemistry (via copycycle.req). Scenarios differ in what the environment supplies.
RAF test with explicit catalysts + single-catalyst knockouts (which proteins are essential).
Usage: python network.py -> network.json"""
import json, math, itertools
from copycycle import req
R = 8.314462618e-3

def build(sc):
    """returns food set, reactions [(name, reactants, products, catalysts)], protein lengths, adaptor genes"""
    kC, kP, prom = sc["carrier_letters"], sc["protein_letters"], sc["promiscuous"]
    CL = [f"c{i}" for i in range(kC)]; PL = [f"p{i}" for i in range(kP)]
    food = {"NH3", "Cu2", "Zn", "Mg", "Xext"} | set(sc["food_extra"])
    rx = []; prot = set()
    def cat(*names):
        for n in names: prot.add(n)
        return list(names)
    # energy currency: activated backbone unit X*
    if "X*" not in food:
        food |= {"bb_pre"}; rx.append(("activate_bb", ["bb_pre", "Cu2"], ["X*", "Cu1"], cat("E_act")))
        rx.append(("reoxidise_Cu", ["Cu1", "Xext"], ["Cu2"], []))           # environment, uncatalysed
    # monomers
    for l in CL + PL:
        if f"M_{l}" not in food and f"A_{l}" not in food:
            steps = sc["syn_steps"]; prev = f"pre_{l}"; food.add(prev)
            for j in range(steps):
                nxt = f"s_{l}_{j}" if j < steps - 1 else f"side_{l}"
                rx.append((f"syn_{l}_{j}", [prev], [nxt], cat("E_syn" if prom else f"E_syn_{l}_{j}"))); prev = nxt
            rx.append((f"attach_{l}", [f"side_{l}", "X*"], [f"M_{l}"], cat("E_attach" if prom else f"E_attach_{l}")))
        if f"A_{l}" not in food:
            rx.append((f"actmono_{l}", [f"M_{l}", "X*"], [f"A_{l}"], cat("E_actm" if prom else f"E_actm_{l}")))
    # carrier copy (template-directed); protein letters go through charging = the code (always specific)
    rx.append(("copy", ["G"] + [f"A_{l}" for l in CL], ["G"], cat("Pol")))
    for l in PL:
        rx.append((f"charge_{l}", [f"A_{l}", f"ad_{l}"], [f"ch_{l}"], cat(f"Chg_{l}")))
        rx.append((f"make_ad_{l}", ["G"] + [f"A_{l2}" for l2 in CL], [f"ad_{l}"], cat("Pol")))   # adaptors transcribed from G
    proteins_needed = None
    # compartment + uptake
    if sc["compartment"]:
        food.add("amph_pre"); prev = "amph_pre"
        for j in range(sc["syn_steps"]):
            nxt = f"amph_{j}"; rx.append((f"amph_syn_{j}", [prev, "X*"] if j == 0 else [prev], [nxt], cat("E_amph" if prom else f"E_amph_{j}"))); prev = nxt
        rx.append(("divide", [prev, "G"], ["cell"], cat("Div")))
        for m in ("Cu2", "Zn", "Mg"):
            rx.append((f"uptake_{m}", [m], [m], cat("Tm" if prom else f"Tm_{m}")))
    rx.append(("recycle", ["G"], [f"M_{l}" for l in CL], cat("Rec")))
    # translation: every protein (incl. Tr itself) made from G + charged adaptors by Tr
    for p in sorted(prot | {"Tr"}):
        rx.append((f"translate_{p}", ["G"] + [f"ch_{l}" for l in PL], [p], ["Tr"]))
    prot.add("Tr")
    return food | {"G"}, rx, sorted(prot)

def raf(food, rx, knock=None):
    on = [r for r in rx if knock not in r[3]]
    while True:
        c = set(food); ch = True
        while ch:
            ch = False
            for _, a, b, _c in on:
                if set(a) <= c and not set(b) <= c: c |= set(b); ch = True
        keep = [r for r in on if set(r[1]) <= c and (not r[3] or any(k in c for k in r[3] if k != knock))]
        if len(keep) == len(on): return c, keep
        on = keep

SC = {
 "S1 soup: activated monomers + adaptors supplied": dict(carrier_letters=4, protein_letters=4, promiscuous=True, syn_steps=3,
      compartment=False, food_extra=[f"A_c{i}" for i in range(4)] + [f"A_p{i}" for i in range(4)]),
 "S2 monomers supplied, cell activates them, compartment": dict(carrier_letters=4, protein_letters=4, promiscuous=True, syn_steps=3,
      compartment=True, food_extra=[f"M_c{i}" for i in range(4)] + [f"M_p{i}" for i in range(4)]),
 "S3 makes own monomers, promiscuous enzymes, 8 protein letters": dict(carrier_letters=4, protein_letters=8, promiscuous=True,
      syn_steps=3, compartment=True, food_extra=[]),
 "S4 makes own monomers, specific enzymes, 8 protein letters": dict(carrier_letters=4, protein_letters=8, promiscuous=False,
      syn_steps=3, compartment=True, food_extra=[]),
}
if __name__ == "__main__":
    out = {}
    for name, sc in SC.items():
        food, rx, prot = build(sc)
        c, keep = raf(food, rx)
        ok = "G" in c and any(r[0] == "copy" for r in keep)
        core = {"copy", "translate_Pol", "translate_Tr"}          # essential = knockout stops self-copy or self-translation
        essential = [p for p in prot if not core <= {r[0] for r in raf(food, rx, knock=p)[1]}]
        codon = 1 if sc["protein_letters"] < sc["carrier_letters"] else math.ceil(math.log(sc["protein_letters"] + 1, sc["carrier_letters"]))
        res = {}
        for n_res in (60, 100, 200):
            L = len(prot) * n_res * codon + sc["protein_letters"] * 20        # + adaptor genes (20 letters each)
            res[n_res] = dict(L=L, NH3_240=req(240, L), C2H6_184=req(184, L), NH3_240_seg1000=req(240, L, Lseg=min(L, 1000)))
        out[name] = dict(n_proteins=len(prot), proteins=prot, raf=ok, essential=len(essential), reactions=len(rx), codon_len=codon, genome=res)
        r = res[100]
        print(f"{name}\n  proteins {len(prot)} (essential {len(essential)}), RAF {ok}, codon {codon}, genome L(100-res) = {r['L']}"
              f" [60-res {res[60]['L']}, 200-res {res[200]['L']}]")
        for k in ("NH3_240", "NH3_240_seg1000", "C2H6_184"):
            q = r[k]; print(f"   {k:16s} Glig<={q['G_lig_max']:.0f}  Gdec>={q['G_dec_min_at_Glig_max']:.0f}  ddG>={q['ddG_min']:.0f}  drive>={q['drive_min_per_link']:.0f} kJ/mol")
    # translation fidelity and chirality requirements (240 K)
    RT = R * 240
    for n_res in (60, 100, 200):
        e = 2 * (1 - 0.5 ** (1 / n_res)) ; out.setdefault("translation_ddG_min", {})[n_res] = RT * math.log(3 / e)
    for L in (1e3, 1e4, 1e5):
        out.setdefault("chiral_ddG_min_240K", {})[int(L)] = RT * math.log(L / 0.1)
    print("translation reader ddG for >=50% functional proteins (neutral fraction 0.5):",
          {k: round(v, 1) for k, v in out["translation_ddG_min"].items()})
    print("stereo-selection ddG per link for >=90% homochiral strands (stereogenic backbone only):",
          {k: round(v, 1) for k, v in out["chiral_ddG_min_240K"].items()})
    json.dump(out, open("network.json", "w"), indent=1, default=str)
