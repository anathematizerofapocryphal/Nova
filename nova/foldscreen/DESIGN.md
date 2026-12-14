# Foldscreen: searching for better "nova protein" backbones (started 9 Dec 2026, ~21:10 UTC)

User direction: search broadly for better protein analogues, not just polish the current lead.

## Question
Which chain chemistries let a short sequence of side-group "letters" pick one compact 3D fold,
with different sequences picking different folds? That is the core of what a protein does:
fold uniqueness carries the catalytic, structural and moving roles.

## Method (foldscreen.py)
- Random 8-mers (9-mers for 3-armed stars) over a 4-letter alphabet:
  - a = isobutyl (apolar)
  - p = cyanomethyl (polar aprotic)
  - b = imidazolylmethyl (base / metal ligand)
  - s = mercaptomethyl (soft metal ligand)
- GFN-FF with ALPB implicit solvent:
  - acetonitrile stands in for polar NH3 (ALPB has no NH3);
  - hexane stands in for warm alkanes / Titan-type liquids.
- Basin hopping: 4 random embeddings + 60 torsion kicks, Metropolis at 2.5 kcal/mol.
- Metal cross-links: free Zn2+ ions, each with 2 explicit NH3 caps. Ions are relocated next to random
  donor atoms during the search.
- Topologies:
  - linear;
  - cyclo_ (head-to-tail ring; contact separation counted around the ring);
  - star3_ (three arms on a Si core).

## Metrics (analyze.py)
- pop300: Boltzmann weight of the global fold among the unique minima found.
- compact: share of sequences whose fold has at least 4 long-range contacts.
- gap: energy of the lowest different fold minus that of the global minimum.
- Expressivity:
  - distinct folds / n;
  - mean contact-map distance between sequences (pairD).
- S = median(pop300 x compact) x pairD.
- Replicate seeds (FS_REP) test whether the search converged.

## Caveats
- Only potential energy is used: conformational entropy and solvent structure are missing, so foldedness is
  overstated for every family. 8-mers do not really fold. Use the results for RANKING only.
- 60 kicks do not converge the global minimum (almost every kick finds a new minimum). Replicates measure this.
- GFN-FF on B-N, Al-N, P=N and Ge backbones is less tested than on organics.

## Families (18 linear + topology/ion variants)
- Organic references: peptide (reference only), peptoid, poly(amidine), aminal-urea, poly(isocyanide),
  vinyl, polyester, polythioether.
- Inorganic and hybrid:
  - polyaminoborane -[NHR-BH2]-;
  - polyaminoalane -[NHR-AlH2]-;
  - polyphosphazene -[N=PMeR]-;
  - polysilazane -[NH-SiMeR]-;
  - polysiloxane -[O-SiMeR]-;
  - polysilane -[SiMeR]-;
  - polygermane;
  - polycarbosilane;
  - polyphosphonate -[O-P(O)R-O-C2H4]-;
  - polyboronate -[O-BR-O-C2H4]-.
- To add if stage A/B points that way:
  - coordination chains (metal nodes in the backbone);
  - Fe-S / Mo-S cluster-cored stars;
  - cyanometallate chains;
  - S-N chains;
  - 2D sheets with sequence-patterned substituents.
