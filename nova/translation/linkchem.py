"""Step between storage and protein, part 2: can the LEAD backbones be made (and unmade) in warm NH3?
Thermodynamics of link formation / ammonolysis for the foldscreen leads, with the solvolysis pipeline
(GFN2 geometry + RRHO at several T; B3LYP-D3BJ/def2-TZVP + IEF-PCM(SVP, eps 22.4)); 1 M standard state.
Reactions (written as cleavage by NH3 unless noted; the reverse is the link-forming condensation):
  BN0  amine exchange onto ammonia-borane: MeNH2 + H3N-BH3 -> MeNH2-BH3 + NH3      (letter monomer supply)
  BN1  dehydrocoupling (formation):        2 MeNH2-BH3 -> MeNH2-BH2-NHMe-BH3 + H2
  BN2  ammonolysis of the dative B-N chain link
  PN1  ammonolysis of an alkyl phosphazene P-N link (reverse = deammoniative condensation)
  PA1  ammonolysis of the P-N link of an alkyl phosphoramidate
  PA2  ammonolysis of the P-O-C link of the same unit (methanol released)
  SA1  ammonolysis of a sulfamide S-N link (the rigid 'strut' backbone)
Usage: python linkchem.py xtb|dft|report"""
import sys, os, json
sys.path.insert(0, "/home/user/nova/solvolysis")
import run as RUN
import numpy as np
REACT = {
    "BN0 amine exchange onto H3N-BH3": (["CN", "[NH3+][BH3-]"], ["C[NH2+][BH3-]", "N"]),
    "BN1 dehydrocoupling 2 MeNH2BH3 -> dimer + H2": (["C[NH2+][BH3-]", "C[NH2+][BH3-]"], ["C[NH2+][BH2-][NH+](C)[BH3-]", "[H][H]"]),
    "BN2 ammonolysis of dative B-N chain link": (["C[NH2+][BH2-][NH+](C)[BH3-]", "N"], ["C[NH2+][BH2-]N", "C[NH2+][BH3-]"]),
    "PN1 ammonolysis of alkyl phosphazene P-N": (["CP(C)(C)=NP(C)(C)=NC", "N"], ["CP(C)(C)=N", "NP(C)(C)=NC"]),
    "PA1 ammonolysis of phosphoramidate P-N": (["CP(=O)(OC)NC", "N"], ["CP(=O)(OC)N", "CN"]),
    "PA2 ammonolysis of phosphoramidate P-O-C": (["CP(=O)(NC)OC", "N"], ["CP(=O)(NC)N", "CO"]),
    "SA1 ammonolysis of sulfamide S-N": (["CNS(=O)(=O)NC", "N"], ["CNS(=O)(=O)N", "CN"]),
}
HART = 2625.4996


def G(smi, T):
    d = RUN.load(smi)
    g = d["G_rrho"]; key = min(g, key=lambda k: abs(float(k) - T))
    return (d["E_gas"] + d["E_d3"] + d["dG_pcm_svp"]["NH3"] + g[key]) * HART


if __name__ == "__main__":
    mode = sys.argv[1]
    sp = sorted({s for r, p in REACT.values() for s in r + p})
    if mode == "xtb":
        for s in sp: print(s, RUN.run_xtb(s)[1], flush=True)
    elif mode == "dft":
        import pyscf.lib as L
        _nt = L.num_threads; L.num_threads = lambda n=None: _nt(1)
        for s in sorted(sp, key=len):
            RUN.run_dft(s, {"NH3"}); print("dft done", s, flush=True)
    else:
        R = 8.314462618e-3; out = {}
        for name, (r, p) in REACT.items():
            row = {}
            for T in (240.0, 298.15):
                dG = sum(G(s, T) for s in p) - sum(G(s, T) for s in r)
                row[T] = dG
            out[name] = row
            print(f"{name:48s} dG(240 K) {row[240.0]:7.1f}   dG(298 K) {row[298.15]:7.1f} kJ/mol (1 M; NH3 as solvent: "
                  f"subtract RT ln 35 = {R*240*np.log(35):.1f}/{R*298*np.log(35):.1f} if NH3 is a reactant)")
        json.dump(out, open("linkchem.json", "w"), indent=1)
