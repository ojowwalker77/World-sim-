# External data of worldsim-render

| File | Content | Source | SHA-256 of the file here | Licence / terms |
| --- | --- | --- | --- | --- |
| `cie1931_2deg_5nm.txt` | CIE 1931 2° colour-matching functions, 360–830 nm, 5 nm | CIE 018:2019 / ISO/CIE 11664-1:2019, read from colour-science 0.4.7 (1-nm table, every fifth row) by `tools/render/gen_render_data.py` | `a146ece8b3de7e0220fc67e75d64eb1f0c11f7dcb07bd9c66faa3eb4aa1aeefe` | CIE tables are freely published; colour-science BSD-3 |
| `colorchecker_babelcolor.txt` | Spectral reflectance of the 24 ColorChecker patches, 380–730 nm, 10 nm | D. Pascale, BabelColor average of 30 charts (2006), read from colour-science 0.4.7 by `tools/render/gen_render_data.py` | `4ce75e052441803a54e5d7553574578caf57dada4277df37864486d6c21ff6f0` | BabelColor public data; colour-science BSD-3 |
| `water_absorption_pope_fry_1997.txt` | Absorption coefficient of pure water, 380–727.5 nm, 2.5 nm (cm⁻¹) | Pope & Fry, Appl. Opt. 36, 8710 (1997); file `https://omlc.org/spectra/water/data/pope97.txt` (S. Prahl, OMLC), fetched 2026-12-12, exact copy | `5c92c6a1e4be125cc9464fab33490ce4eb883fca7e84a21b0ca2b906cb35c8a7` | published data, cite the paper |
| `gold_johnson_christy_1972.yml` | Optical constants n, k of gold, 188–1937 nm | Johnson & Christy, Phys. Rev. B 6, 4370 (1972); refractiveindex.info database file `database/data/main/Au/nk/Johnson.yml` (github.com/polyanskiy/refractiveindex.info-database, master), fetched 2026-12-12, exact copy | `9f4bdab6bd49f7c6a1c48b5fb5482c7448caf4b6de39594a34ecd66dcf592774` | CC0 |

The Sun's spectrum, the air's Rayleigh cross sections and the standard
atmosphere are not copied here: the renderer reads them from
`worldsim-radiation`. Water density comes from IAPWS-95 in `worldsim-thermo`.
