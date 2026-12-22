# Measured gas solubilities near 298 K, 1 atm (literature pull)

Values are mole fraction x of dissolved gas at 101.325 kPa (1 atm) partial pressure, unless noted.
Every value below was read from the text layer of a fetched IUPAC Solubility Data Series page PDF
(srdata.nist.gov, volumes 27/28 methane), not from a search snippet. Each was cross-checked where possible
against the tabulated Gibbs energy: RT·ln(1/x) reproduces the printed ΔG within ~0.05 kJ/mol for hexane, methanol and benzene.

| gas or solute | liquid | T | value | unit | source | note |
|---|---|---|---|---|---|---|
| methane | n-hexane | 298.15 K | 5.01 × 10⁻³ | mole fraction x | https://srdata.nist.gov/solubility/IUPAC/SDS-27-28/SDS-27-28-pages_202.pdf | IUPAC SDS 27/28 (Clever, 1984), tentative smoothed Table 1 at 101.325 kPa. Pentane value quoted in same text: 6.02e-3 (Makranczy, possibly 15–20% high). |
| methane | methanol | 298.15 K | 8.68 × 10⁻⁴ | mole fraction x | https://srdata.nist.gov/solubility/IUPAC/SDS-27-28/SDS-27-28-pages_582.pdf | IUPAC SDS 27/28 (Clever, 1985), tentative Table 1 (header "10⁴ x"), at 0.1013 MPa. Note: a search snippet gave 12.8e-3; that is NOT supported by the table and is discarded. |
| methane | benzene | 298.15 K | 2.05 × 10⁻³ | mole fraction x | https://srdata.nist.gov/solubility/IUPAC/SDS-27-28/SDS-27-28-pages_493.pdf | IUPAC SDS 27/28 (Clever), Arenes section Table 1, "101.325 kPa methane partial pressure", tentative; ΔG 15.300 kJ/mol. |
| methane | benzene | 298.15 K, 1.0 MPa | 0.018 | mole fraction x | https://srdata.nist.gov/solubility/IUPAC/SDS-27-28/SDS-27-28-pages_511.pdf | Frolich et al. 1931, read off a graph by the evaluator (Young 1986), classed doubtful. NOT 1 atm; listed only for reference. |
| methane | perfluoroheptane (C7F16) | 298.15 K | 8.258 × 10⁻³ | mole fraction x | https://srdata.nist.gov/solubility/IUPAC/SDS-27-28/SDS-27-28-pages_682.pdf | Kobatake & Hildebrand, J. Phys. Chem. 1961, 65, 331; smoothed value (header "10³ x"). Experimental point at 298.15 K printed as 8.262e-3. Perfluorohexane NOT found. |
| methane | octamethylcyclotetrasiloxane (D4) | 298.15 K | 9.40 × 10⁻³ | mole fraction x | https://srdata.nist.gov/solubility/IUPAC/SDS-27-28/SDS-27-28-pages_724.pdf | Clever (1985) smoothed Table 1 (header "10³ x"), 101.325 kPa; based on Chappelow & Prausnitz (ref 1) and Wilcock et al. 1978. Independent Wilcock et al. value at 298.15 K: 9.384e-3 (same page). |
| methane | tetrahydrofuran | 298.15 K | 1.94 × 10⁻³ | mole fraction x | https://srdata.nist.gov/solubility/IUPAC/SDS-27-28/SDS-27-28-pages_640.pdf | Guerry (ref 3), tentative per Clever (ethers evaluation), 101.325 kPa. Only one THF data source in this volume. Furan NOT found. |
| methane | N-methylformamide | 298.15 K | 4.92 × 10⁻⁴ | mole fraction x | https://srdata.nist.gov/solubility/IUPAC/SDS-27-28/SDS-27-28-pages_709.pdf | de Ligny, Denessen & Alfenaar, Recl. Trav. Chim. Pays-Bas 1971, 90, 1265; compiled by Clever, 101.325 kPa (header "10⁴ x"). Closest amide found; DMF and N-methylacetamide not found as x. |
| methane | N,N-dimethylformamide | 293.15 K (20 °C) | 0.31 | Bunsen coefficient, cm³(STP) cm⁻³ atm⁻¹ | https://srdata.nist.gov/solubility/IUPAC/SDS-27-28/SDS-27-28-pages_709.pdf | Haidegger, Szebenyi & Szekely, Magy. Kem. Foly. 1958, 64, 365; absorption at 760 mmHg, Bunsen as printed in compiler's table. Mole fraction NOT printed; 298.15 K not measured. Partial data only. |

## Pairs requested but NOT found in the IUPAC/literature pages checked

- **Acetonitrile** (any gas): no entry in the nitrogen-compound pages checked (SDS 27/28 pages 709 contains aniline, N-methylformamide, DMF only).
- **Dimethyl sulfide / thiophene**: no entry. The sulfur section (SDS 27/28 pages 702) has carbon disulfide and dimethyl sulfoxide only (methane x = 1.272e-3 CS2 at 298.15 K; 3.86e-3 DMSO, Dymond vs Lenoir — these are NOT requested solvents and are not in the table above).
- **Furan**: no entry found.
- **Tetramethylsilane / hexamethyldisiloxane**: no entry found (only D4 in SDS 27/28 pages 724).
- **Perfluorohexane**: no entry found (perfluoroheptane only).
- **2,2,2-Trifluoroethanol**: no entry found.
- **Amides**: DMF only as Bunsen coefficient (above); N-methylformamide as x (above). N-methylacetamide and formamide not found.
- **Benzene/hexane/methanol with ethane, nitrogen or CO2**: not recorded. Search snippets pointed to IUPAC SDS 10 (nitrogen, benzene and hexane sections), SDS 50 (CO2 in non-aqueous solvents, ≤200 kPa) and Battino, Rettich & Tominaga 1984 (JPCRD 13, 563; nitrogen in hydrocarbons at 0.101325 MPa). None of these pages were fetched, so no values are recorded. A Hildebrand & Gjaldbaek snippet (benzene 0.124, n-hexane 0.239 at 25 °C) has no gas or pressure basis attached and was discarded.
- **Ethane** in any liquid at 298 K: not searched beyond the methane volume's scope (ethane data sit in SDS vol 9, not fetched).

## Cryogenic (90–200 K) data in liquid methane or ethane

- **No measured mole fractions found** for methanol, acetonitrile, amides or silanes in liquid methane or ethane.
- NASA JPL Titan task page (https://astrobiology.nasa.gov/nai/annual-reports/2011/jpl-titan/task-331-solubility-of-gases-and-organics-in-liquid-methane-and-ethane/index.html): says gas solubilities in liquid methane and ethane at 94 K (Table 1, argon and krypton) and aromatic solubilities in liquid methane (Table 2) are in tables shown only as images; no numbers in the page text. Not recorded.
- Nitrogen in methane/ethane at 90–110 K appears only in molecular dynamics work (arXiv 1910.13343); not a measurement, not recorded.

## Not verified / discarded

- Search snippet "methanol 12.8 × 10⁻³ at 298.15 K": contradicted by the IUPAC table (8.68 × 10⁻⁴). Discarded.
- Search snippet "hexane methane value not shown": superseded by table above.
- Bottger et al. (methane in hexane at 273–293 K, per kg solvent): found on the NIST ThermoML page https://trc.nist.gov/ThermoML/10.1016/j.jct.2016.03.038.html only as a search-result title; not opened, not recorded.
- Search-snippet results for ethanol, 2-propanol, ethers and acetone are outside the requested list and are not recorded.
