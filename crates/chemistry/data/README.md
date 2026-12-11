# Vendored reference data

## grimech30.dat, thermo30.dat

- **What:** GRI-Mech 3.0 reaction mechanism (53 species, 325 reactions) and
  its thermodynamic data (NASA 7-coefficient polynomials), CHEMKIN-II format.
- **Source:** <http://combustion.berkeley.edu/gri-mech/version30/files30/>,
  retrieved 2026-12-11 (the cloud build environment cannot reach that host,
  so the files were read there in a browser and taken from a byte-identical
  copy: same length, 29 134 and 17 346 bytes, and same FNV-1a-32 hash,
  `36580da7` and `0f67787e`, as the files served by Berkeley).
- **Reference:** G. P. Smith, D. M. Golden, M. Frenklach, N. W. Moriarty,
  B. Eiteneer, M. Goldenberg, C. T. Bowman, R. K. Hanson, S. Song,
  W. C. Gardiner Jr., V. V. Lissianski & Z. Qin, *GRI-Mech 3.0* (1999),
  <http://combustion.berkeley.edu/gri-mech/>.
- **Modification:** none.
- **SHA-256:**
  - `grimech30.dat`: `a7726208619d27b50e43b9fb6b27dc0a737003c049cc79e0a849bc75301cd763`
  - `thermo30.dat`: `8d918b771aa965fe05e8c8f1f7e926a5326ebc90e7fc923ce129dc118b634dcc`

  Both are pinned in `tests/data_integrity.rs`.

GRI-Mech 3.0 was optimised for natural-gas (methane) combustion and NO
formation, 1000–2500 K, 10 Torr–10 atm, equivalence ratios 0.1–5 (premixed).
See `docs/models/gas-kinetics.md` for what that means for other fuels.

## transport30.dat

- **What:** GRI-Mech 3.0 transport data: per species the geometry index,
  Lennard-Jones well depth ε/k_B (K) and diameter σ (Å), dipole moment
  (debye), polarizability (Å³) and rotational relaxation number at 298 K,
  CHEMKIN TRANSPORT format (110 species).
- **Source:** <http://combustion.berkeley.edu/gri-mech/version30/files30/transport.dat>,
  retrieved 2026-12-11 in a browser (the cloud build environment cannot
  reach the host). The vendored file was rebuilt from the page text and
  checked byte for byte against the served file: same length (8 118 bytes)
  and FNV-1a-32 hash `20cf79f5`, computed in the browser on the bytes
  served by Berkeley.
- **Reference:** as above (GRI-Mech 3.0).
- **Modification:** none.
- **SHA-256:** `e2ef4437568311ad0ba6c2311a564966c9accb2b43ea3157b764c1e8febc5825`,
  pinned in `tests/data_integrity.rs`.
