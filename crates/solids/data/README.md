# Material data provenance

The mineral and rock values in `src/materials.rs` were transcribed by hand
from the documents below on 2026-12-11. The cloud build environment cannot
reach most publisher hosts, so each document was read through a web fetcher
that returned its text (for scanned PDFs, OCR). Values from garbled OCR were
not used. Where a value is quoted from a secondary document, both are named.

| Values | Read from | Primary source |
| --- | --- | --- |
| α-quartz Cij, density, SDs | Ogi et al. 2006, J. Appl. Phys. 100, 053511, Table I (Osaka University repository PDF) | same |
| calcite Cij and uncertainties | abstract of Chen et al. 2001, Am. Mineral. 86, 1525 (De Gruyter Brill page, doi:10.2138/am-2001-11-1222) | same |
| forsterite Cij, aggregate K and G | da Silva, Stixrude & Wentzcovitch 1997, GRL 24, 1963, Table 1, "Experiment" column (UCL repository PDF) | Kumazawa & Anderson 1969; Yoneda & Morioka 1992; Zha et al. 1996 |
| olivine density trend 3.222 + 1.182 X_Fe g cm⁻³ | Caltech chapter "Elasticity and solid-state geophysics", Table 18.2 | Duffy & Anderson 1989, JGR 94, 1895 |
| halite Cij, density | Chang 1965 (NASA NTRS 19650013595), Tables I–II | same |
| quartz conductivity 14.62 ⊥c, 24.36 ∥c mcal cm⁻¹ s⁻¹ °C⁻¹ | Robertson 1988, USGS OFR 88-441, p. 20 (consistent with the quoted Voigt average 17.90: (2·14.62 + 24.36)/3 = 17.87) | Birch & Clark 1940 |
| quartz expansion 13.55e-6 (a), 7.43e-6 (c) K⁻¹ at 20 °C; cell a 4.9137, c 5.4047 Å, Z 3 | Sutter & Yavaş 2017, arXiv:1612.07049 | Kosinski, Gualtieri & Ballato 1992; Kihara 1990 |
| calcite expansion 23.58e-6 (∥c), −5.22e-6 (⊥c) K⁻¹, 20–100 °C | Rosenholtz & Smith 1949, Am. Mineral. 34, 846, Table 1 | same |
| calcite theoretical density 2.712 g cm⁻³ | Diment & Pratt 1988, USGS OFR 88-690, Table 1 | same |
| formula weights 60.084, 100.087, 58.442 g mol⁻¹ | Robertson & Hemingway 1995, USGS OFR 95-622, Table 5 | Robie & Hemingway 1995, USGS Bulletin 2131 |
| Lac du Bonnet granite ρ, E, ν, V_P, V_S, σ_ci, σ_cd (130 m) | Eberhardt, Stead & Stimpson 1999, Can. Geotech. J. 36, 239, Tables 4–6 (UBC PDF) | same |
| Lac du Bonnet granite UCS 206.9 MPa | Szczepanik et al. 2003, ISRM Congress, Table I (UBC PDF) | Eberhardt et al. 1998 |
| Mode I K_IC of Äspö diorite, Aue and Mizunami granite, Carrara marble, Flechtingen sandstone, Rüdersdorf limestone (MPa m^½, ±, n) | Backers 2004, Potsdam dissertation, Tab. 4-2 p. 24 (publishup.uni-potsdam.de PDF); sandstone corrected/uncorrected values from Sec. 4.2.2 p. 25 | same (ISRM Chevron Bend) |

Unit conversions: 1 mcal cm⁻¹ s⁻¹ K⁻¹ = 0.4184 W m⁻¹ K⁻¹ (thermochemical
calorie, 4.184 J exactly); 10¹² dyn cm⁻² = 100 GPa; g cm⁻³ = 1000 kg m⁻³.

Sign convention: C14 follows the IEEE 1949 axes used by the sources (z ∥ c,
x ∥ a), with the stiffness matrix of Ogi et al. (2006, Eq. 1); calcite uses
the trigonal-cell setting of Chen et al. (2001). Both sources report C14 < 0.
