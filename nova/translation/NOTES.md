# Translation: the steps between information storage and the nova protein (started 9 Dec ~23:15 UTC)
User question (23:05): "Have you considered the steps between [storage and protein structure] yet?"
Plan: (1) template fidelity from computed metal-ligand energies; (2) link-forming chemistry for the lead
backbones (B-N dehydrocoupling, P=N condensation, P-N phosphoramidate) in NH3-like solvent, with/without metal
catalyst; (3) kinetic model of one copy-and-translate cycle vs climatic timescales.

## (1) template_fidelity.py, first result (23:20)
- Both Cu+ and Zn2+ prefer thiolate (Cu: MeS- -52 vs acetate -5; Zn: -74 vs -46). A Cu/Zn template therefore
  CANNOT encode S vs O: both sites bind S (Zn->acetate error = 1.0). Hard ions prefer O (Al: acetate -101;
  Mg: acetate -47). The working code is hard/soft: Cu (or Zn) -> S letter, Al/Mg -> O letter. Needs the Al:MeS-
  and Mg:MeS- energies (running now) to quantify.
- Cu site alone: error per letter ~5e-11 at 240 K, 5e-9 at 300 K (S vs O, ddG 47 kJ/mol). Sites are never
  empty at mM monomer: binding beats 35 M solvent NH3 by a wide margin.
- PROBLEM found: absolute binding of -50 to -100 kJ/mol per site means a finished 8-site product holds on with
  hundreds of kJ/mol and is never released (reversibility cap from the heredity work). Fidelity needs only
  the DIFFERENCE ddG; release needs weak ABSOLUTE binding. Fix to model next: a background competing ligand
  (e.g. SCN- or Cl- at high concentration, or a weaker donor version of each letter) that lifts all binding by
  a constant, keeping ddG, so that each site binds by only a few RT; then error is set by ddG AND by empty sites.
- Imidazole cannot be read by any metal here (no contrast with solvent NH3).

## (1b) The release problem, quantified (release_check.out, 23:30)
- To beat neat NH3 (35 M) a monomer at 10 mM needs a per-site affinity of ~16 kJ/mol at 240 K (ln 3500 RT).
- If every site of a finished 8-mer stays bound, the product sits on the template with ~65 RT: it never comes off.
  A one-for-one ligand exchange has dS ~ 0, so a 240 -> 330 K swing only scales this by 0.73. A temperature
  swing cannot release a metal-templated product. (In the organic copy model, release worked because each
  site was only ~1 RT.)
- Consequences for the architecture:
  (a) WHOLE-TEMPLATE direct copying with metal sites fails on release. Reading must be LOCAL and processive,
      like the ribosome: only one or two sites engaged at a time, and the product grows away from the template.
  (b) Or a CHEMICAL switch releases each site after the link is made:
      - redox: Cu(I) -> Cu(II) changes the preferred letter; the redox-lock idea in ligandfield/;
      - protonation: NH4+ turns the bound thiolate/carboxylate into a weak neutral donor;
      - the link-forming step consumes the binding group.
- Next: model a processive local reader (site-by-site binding, linking and release) with the computed ddG, and
  check which switch exists in NH3 (Cu(II)/Cu(I) potential and thiol acidity in NH3).

## (1c) Hard/soft code confirmed (00:20 UTC 10 Dec)
- Mg2+: acetate -47, MeS- +38 kJ/mol (thiolate is pushed out of the inner sphere, Mg-S 3.3 A). ddG = 85 kJ/mol.
- Cu/Mg template reading S/O letters at 10 mM monomer: error per letter 5e-11 (Cu site) and <1e-15 (Mg site)
  at 240 K; 5e-9 / 2e-15 at 300 K; I = 1.000 bit per site. Zn/Mg: Zn-site error 8e-7 (240 K), 1e-5 (300 K).
- So the selection step of a metal-ion code is far more accurate than needed (Earth translation ~1e-4).
  The bottleneck is not accuracy but RELEASE (section 1b) and linking chemistry.
- (01:25) Al3+: MeS- -65, acetate -101 kJ/mol -> Al prefers O by 36 kJ/mol (Mg by 85). Cu/Al template, 10 mM:
  error per letter 5e-11 (Cu) and 9e-9 (Al) at 240 K; 5e-9 and 4e-7 at 300 K. Zn/Al: Zn site 8e-7 / 1e-5.
  Best hard ion for the O letter: Mg (largest discrimination), Al second.

## (1d) Processive local reader: the release problem is solvable (processive.py / processive.out, 00:55 UTC 10 Dec)
Model: two-site window; per site an absorbing Markov chain (solvent / right / wrong bound -> linked), rates from
the DFT dG (240 K, taken T-independent) with interchange kinetics k_on = k_ex c/[NH3], k_off = k_ex exp(dG/RT);
k_ex = water-exchange values + Arrhenius (Mg, Al, Cu(II) measured; Cu(I), Zn estimated), +-2 decades checked.
- Cu/Mg template (S letter on Cu+, O letter on Mg2+), 10 mM monomers, k_link <= 1 s-1:
  error 4e-10 to 4e-7 per letter; 100-letter protein in 3.1 yr (240 K), 7.6 d (270 K), 3.4 h (300 K).
  Release of the previous letter is the slow step (Mg-acetate: 22 d at 240 K, 4 min at 300 K).
- Al as the O reader fails twice: release takes ~1e18 yr, and BOTH letters bind so tightly that whichever arrives
  first is linked (error 0.25 even though ddG = 37 kJ/mol). Zn as the S reader: the wrong (acetate) letter is
  also sticky (-46), so fidelity is kinetic and poor (1e-2..0.25) unless linking is extremely slow; release 44 yr
  per letter at 240 K. => Selection must be equilibrium, so the WRONG letter must come off faster than linking.
- Design rule found: linking must be slower than the wrong letter's off-rate (here k_link < ~1e3 s-1 for 1e-4).
  A slow, catalyst-limited link step is an advantage, not a defect (cf. Hopfield-type delays on Earth).
- Ideal letter window (k_ex 1e6 s-1): right letter dG between -50 and -21 kJ/mol at 240 K (-63..-26 at 300 K),
  wrong letter >= 18-23 kJ/mol weaker. Cu-thiolate (-52) and Mg-acetate (-47) sit at the strong edge: workable.
- Tether rebinding (a letter that lets go is still tied to the product, EM 0.1-1 M): if the reader moves on fast
  (k_tr >= 1e3 s-1) the cost is x1.4-5; with a slow step (k_tr = 1 s-1) the 100-mer takes 1e3-1e4 yr at 240 K
  (too slow) but 7-70 yr at 300 K. So the reader needs a ratchet (link step drives the move, or a switch).
- Relative kinetic rule: climate shifts take >= 1e3 yr; a cell that makes its proteins in days to years at
  270-300 K (or years at 240 K) is fast enough. Coldest worlds (<240 K) need a switch.
Switch test queued (readout_switch.py, after linkchem): MeSH and AcOH bound to Cu/Zn/Mg, NH4+/NH3 proton transfer,
and Cu(II) vs Cu(I) letter preference.

## (1e) Architecture that follows from the numbers (reasoning, 01:00 UTC 10 Dec)
- A metal-ion pattern cannot be the durable gene: Cu+ and Mg2+ exchange in microseconds to milliseconds, so a
  pattern of loose ions scrambles. The durable gene is a COVALENT strand of S and O letters (thiolate and
  carboxylate heads on a fixed backbone). Ions are loaded onto it from solution: an S site picks Cu+, an O site
  picks Mg2+ (the same 90 kJ/mol double difference, read from the ligand side).
- Each loaded ion then picks the matching monomer head: S-Cu-S and O-Mg-O bridges. So reading copies LIKE WITH
  LIKE (S opposite S), not complement: one round of metal-bridged reading is a direct copy. Two selection steps
  per site: error ~ 2 x the per-step values above, still <= 1e-6 at k_link <= 1 s-1.
- Translation into a 4-letter nova protein (a, p, b, s side groups from the foldscreen): an adaptor monomer with
  TWO heads reads a 2-site codon (2 binary sites = 4 codons = 4 residue types) and carries one side group,
  like a tRNA. Copying (replication) uses one-head monomers; translation uses two-head adaptors on the same gene.
- Release and the tether ratchet (1d) apply unchanged; per codon the reader pays two releases.
To check by computation: (i) the Cu+/Mg2+ choice of a covalent S or O site from solution (ligand-side readout:
reuse the dG table, plus Cu+/Mg2+ concentrations); (ii) whether a two-head adaptor binds both sites without strain
(conformer search on a model codon); (iii) Cu+ crossover: an S site bridging to an O head.

## (2) Link chemistry in NH3 (linkchem_report.out, 01:40 UTC 10 Dec; B3LYP-D3BJ/def2-TZVP + PCM(NH3), GFN2 RRHO)
dG at 240 K, 1 M; for ammonolysis the neat-solvent correction (-RT ln 35 = -7.1) is applied in the second number.
| step | dG (1 M) | in neat NH3 |
| BN0 letter amine loads onto H3N-BH3 (MeNH2 + H3N-BH3 -> MeNH2-BH3 + NH3) | -14.1 | -21 |
| BN1 dehydrocoupling 2 MeNH2-BH3 -> dimer + H2 | -15.2 | -15 (more if H2 escapes: -RT ln(1/pH2)) |
| BN2 ammonolysis of the dative B-N chain link | +15.2 | +8.1 |
| PN1 ammonolysis of P-N in an alkyl P=N-P chain | +58.7 | +51.6 |
| PA1 ammonolysis of phosphoramidate P-N | +12.1 | +5.0 |
| PA2 ammonolysis of phosphoramidate P-O-C | +38.1 | +31.0 |
| SA1 ammonolysis of sulfamide S-N | +13.2 | +6.1 |
- Every lead backbone survives NH3 at equilibrium, but B-N, phosphoramidate P-N and sulfamide only by 5-8 kJ/mol
  (1-8 % of links cut at equilibrium if the barrier allows it). The alkyl phosphazene P-N is far safer (+52).
  Note: the old solvolysis 'P=N -14' cleaved the P=N double bond in a different model; here the chain P-N single
  bond is cut. Both matter: P=N tautomer chemistry still needs a check.
- B-N assembly is a two-step, downhill route made of solvent-compatible pieces: amine letters load onto borane
  (-21 kJ/mol in neat NH3), then dehydrocoupling joins them (-15 kJ/mol, H2 leaves). This is the first link-forming
  reaction in the project that is downhill in NH3 without an activated monomer. Real dehydrocoupling needs a
  catalyst (Rh, Ti, Fe, Ni on Earth); its slowness fits the reader's 'slow link' rule (1d).
- Weak point: a B-N link 8 kJ/mol from ammonolysis needs a kinetic barrier >= ~95 kJ/mol for a lifetime of years at 240 K (90 -> ~3 months).
  Next: barrier for BN2 (and PA1) by TS search; H2S/SO2/HF versions of the same reactions.

## (3) Protonation switch: PCM fails, cluster-continuum running (02:00 UTC 10 Dec)
- Bare PCM (readout method): MeS- + NH4+ -> MeSH + NH3 -76, acetate + NH4+ -> AcOH + NH3 -48 kJ/mol. The acetate
  value contradicts experiment (acetic acid is levelled = a strong acid in liquid NH3, so this must be uphill):
  continuum solvation misses the specific H-bonds that carry most of NH4+ and anion solvation.
  => Every PCM energy that changes ionic charge state is suspect by tens of kJ/mol. The letter-exchange dG in the
  readout table keep the charge on the complex constant except anionic letters (acetate, MeS-, HS-) going from free
  to bound; these could carry a common offset, which cancels in the ddG (fidelity) but NOT in absolute binding
  (release rates). To check with the same cluster treatment for one complex.
- inorganic/protonation.py: A-(NH3)3 + NH4+(NH3)4 -> HA(NH3)3 + (NH3)5, calibrated on the acetate sign.
- (02:20) Cu+ + MeSH (neutral thiol) replacing NH3: dG = +34.7 kJ/mol (vs thiolate -52.3). Protonation turns the S
  letter OFF completely (87 kJ/mol switch). Cycle for protonating the BOUND letter:
  Cu-SMe + NH4+ -> Cu-S(H)Me+ + NH3  = dG_pt(free, PCM -76) + 87 = +11 kJ/mol (PCM pieces; the free-anion error
  cancels, the NH4+ error does not: NH4+ is under-solvated by PCM, so the true value is probably MORE uphill).
  If ~+11: at 1 M NH4+ 0.4 % of bound letters are protonated, and these leave at once -> release ~1e7x faster
  than thiolate dissociation. A working acid switch, provided the proton is delivered LOCALLY: free monomers
  protonated in bulk would stop binding (MeSH +35), so bulk NH4+ blocks loading. Options: an NH4+-like group on
  the reader next to the exit site (ribosome-like local chemistry), or a temporal cycle (load at low NH4+,
  release at high NH4+). Firm numbers wait for the cluster-continuum dG_pt (protonation.py).
- (03:00) Mg2+ + AcOH (neutral acid, carbonyl O) replacing NH3: +25.8 kJ/mol (acetate -47.3): the O letter
  also switches OFF on protonation (73 kJ/mol). Protonating the BOUND letter, Mg-OAc+ + NH4+ -> Mg-AcOH2+ + NH3:
  +25.5 (PCM pieces). At 1 M NH4+: 3e-6 protonated; release through that route ~k_ex(Mg) x 3e-6 = 3e-2 s-1 at
  240 K (30 s) vs 22 d for direct acetate loss. Both letters have an acid switch worth 1e5-1e7 in release rate,
  pending the cluster-continuum correction (protonation.py: NH4+(NH3)4, (NH3)5, acetate(NH3)3 done).
- (03:30) Cluster-continuum calibration PASSES qualitatively: in AcOH(NH3)3 the acid proton moves onto NH3 during
  the GFN2 optimisation (NH4+...acetate contact pair, N-O 2.65 A; O-H 1.57 A). Molecular acetic acid is not stable
  even with three NH3 around it, which is the known behaviour (levelled, strong acid in liquid NH3). The cluster
  'reaction' energy (-5.3 kJ/mol) is therefore ion pairing, not protonation. Bare PCM (-48) was qualitatively wrong.
  Consequence: a carboxylate letter cannot be protonated by NH4+ in NH3, free or (even less) bound to Mg2+. The
  PCM-based +25.5 for the bound Mg-OAc switch is far too favourable. The ACID SWITCH FAILS FOR THE O LETTER in NH3.
  The S letter (thiolate) is the open case: MeS-(NH3)3 / MeSH(NH3)3 running.
- (03:50) Ca2+: acetate -63 (chelating, CN 7), MeS- -39, H2O +27 -> O-vs-S contrast only 24 kJ/mol (Mg 85).
  Reader model Cu/Ca: faster (100-mer 242 d at 240 K vs 3.1 yr for Cu/Mg at k_link 1e-3) but sloppier
  (1e-3 per letter at 240 K; 8e-5 at 270 K; 4e-5 at 300 K), because the wrong S letter also sticks to Ca.
  Mg stays the accurate O reader; Ca is the fast, error-prone one. Zn2+ + MeSH: +43 (thiolate -74) - same
  on/off contrast as Cu.
- (04:05) Cluster-continuum thiol result: MeS-(NH3)3 + NH4+(NH3)4 -> MeSH(NH3)3 + (NH3)5 = -13.5 kJ/mol (thiol stays
  a thiol, S-H 1.37 A). PCM said -76. With bare-PCM MeS- and the solvated NH4+ cluster: -20.4 -> the anion's
  PCM error is only ~7 kJ/mol; nearly all of the error (~55) was NH4+. => The readout table's absolute anion binding
  energies stand to within ~10 kJ/mol; release-rate estimates (1d) are not badly off.
  Free thiolate vs NH4+: [MeSH]/[MeS-] ~ 25 x [NH4+]/M at 240 K -> thiolate monomers stay loadable below ~10 mM NH4+.
- Bound letters with the SOLVATED proton donor (complex + NH4+(NH3)4 -> protonated complex + (NH3)5):
  Cu-SMe +67, Zn-SMe +96, Mg-OAc +81 kJ/mol.  ACID SWITCH FAILS FOR ALL LETTERS IN NH3: a solvated NH4+ is too weak an
  acid to protonate a metal-bound letter (ammonia levels every acid down to NH4+). The +11 / +25 PCM estimates
  were artefacts of the under-solvated NH4+.
- Solvent division of labour (user rule: different solvents can do different jobs): an acid switch needs a solvent
  whose solvated proton is far stronger than NH4+ - liquid H2S (H3S+) or HF (H2F+). A reader working in NH3
  could release into an H2S-rich phase/interface. To compute: same cycle with H3S+(H2S)n in an H2S continuum.
  Remaining NH3 options: Cu(I)/Cu(II) redox (running next), link-driven ratchet, warmer operation.
