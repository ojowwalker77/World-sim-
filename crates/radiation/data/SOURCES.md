# External data of worldsim-radiation

Every file here is an exact copy, or a lossless reformatting by a script
in `tools/radiation/`, of published data. The SHA-256 of each original is
recorded, and the scripts refuse inputs that do not match.

| File | Content | Source | Original SHA-256 | Licence / terms |
| --- | --- | --- | --- | --- |
| `hitran_isotopologues.txt` | isotopologue table, TIPS-2025 partition sums | HAPI 1.3.0.0 (PyPI `hitran-api`); Gamache et al., JQSRT 345, 109568 (2025) | — (generated, `gen_hitran_metadata.py`) | MIT (HAPI) |
| `hitran/*.par.xz` | HITRAN2024 line lists (160-character `.par` records), all isotopologues, 0–50 000 cm⁻¹: H₂O, CO₂, O₃, N₂O, CH₄, O₂, N₂ | hitran.org/lbl/api, fetched 2026-12-11/12 by `fetch_hitran.py`; Gordon et al., JQSRT 109807 (2026), doi:10.1016/j.jqsrt.2026.109807 | uncompressed files: `hitran/MANIFEST.txt` | HITRAN terms of use: free for research, cite the HITRAN paper |
| `mt_ckd_h2o_4.3.txt` | MT_CKD 4.3 water-vapour continuum coefficients | `data/absco-ref_wv-mt-ckd.nc`, github.com/AER-RC/MT_CKD commit 679f0a4 (2024-05-08); `gen_mt_ckd.py` | `69944eb8b045c268e2daeb2cddf536b99f9e9efe7e91c425067b46a5b287ddb3` | © AER Inc. 2022; research use and redistribution with notice (kept in the file header) |
| `mt_ckd_continua_4.3.txt` | MT_CKD 4.3 CO₂, O₃, O₂, N₂ continuum tables | LBLRTM `contnm.f90`, github.com/AER-RC/LBLRTM commit a85ac73 (MT_CKD 4.3 submodule); read from the compiled COMMON blocks (`dump_contnm.f90`) and two local DATA tables, `gen_lblrtm_continua.py` | `6fbf59aa45b065515e0b95ae11d89d63981c1c844c08ee111039d4085bbec281` (contnm.f90) | © AER Inc.; research use and redistribution with notice (kept in the file header) |
| `tsis1_hsrs_fs_1nm.txt` | TSIS-1 HSRS v2, full spectrum 115 nm–200 µm, 1-nm bins | LASP LISIRD `tsis1_hsrs_binned_fs` (`https://lasp.colorado.edu/lisird/latis/dap/tsis1_hsrs_binned_fs.csv`), read 2026-12-11; `gen_hsrs.py`; Coddington et al., GRL 48, e2020GL091709 (2021) and ESS 10, e2022EA002637 (2023) | `e63693db630363c0263847154a6aec4c3828d94ac13605dab27949de58f19bc1` | NASA/LASP public data |
| `clouds/*.txt` | ecRad liquid (Mie) and ice (Baum 2014) scattering tables | ecRad commit 646ee28 `data/`; `gen_cloud_scattering.py` | in file headers | Apache-2.0 (ECMWF) |
| `aerosols/ifs_50r1.txt` | IFS cycle 50R1 aerosol optics (11 optical models) | ecRad commit 646ee28 `data/aerosol_ifs_50R1.nc`; `gen_aerosol_optics.py` | `023c885d114e18e21d24f73db2c2ce0544dba19f3ae56c7ca61005f2e3cefa86` | Apache-2.0 (ECMWF) |
| `ecrad_meridian/*.txt` | ecRad IFS meridian test input and ecCKD Tripleclouds reference fluxes | ecRad commit 646ee28 `test/ifs/`; `gen_meridian.py` | in file headers | Apache-2.0 (ECMWF) |
| `rfmip/input.txt` | RFMIP-IRF atmospheric conditions, 100 sites × 18 experiments | UColorado-RFMIP-1-2 (rrtmgp-data `examples/rfmip-clear-sky/inputs`); `gen_rfmip.py` | in file header | CC BY-SA 4.0 (University of Colorado) |
| `rfmip/lblrtm_means.txt` | profile-weighted mean LBLRTM fluxes per experiment (derived statistics only) | AER LBLRTM-12-8 rad-irf r1i1p1f1, CMIP6 ESGF v20190514; `gen_rfmip.py` | in file header (ESGF checksums) | source CC BY-NC-SA 4.0 (AER) |

Unpack the line lists with `xz -dk crates/radiation/data/hitran/*.par.xz`
(or fetch them again with `python3 tools/radiation/fetch_hitran.py DIR`,
which checks them against the manifest; HITRANonline updates the database
in place, so a later fetch may differ, and the files here remain the
reference). The engine never reads these at run time: the fast gas optics
are generated from them offline.

Test oracles in `crates/radiation/tests/data/` record their generating
script in their header.
