# Vendored reference data

## codata-2022-allascii.txt

- **What:** the complete listing of the 2022 CODATA recommended values of the
  fundamental physical constants.
- **Source:** NIST, <https://physics.nist.gov/cuu/Constants/Table/allascii.txt>,
  retrieved 2026-12-11.
- **Reference:** P. J. Mohr, E. Tiesinga, D. B. Newell, B. N. Taylor,
  Rev. Mod. Phys. 97, 025002 (2025), <https://doi.org/10.1103/RevModPhys.97.025002>.
- **Modification:** trailing whitespace removed from each line. Nothing else.
- **SHA-256 of the original NIST file:** `77fb90e66c40db3e6eb16630bc9c88e4c7c8beddbe5e71be406f2f26e3f67e67`
- **SHA-256 of this vendored copy:** `6640cea703261eb691fd9c61d421791c6ed585fd5b1b4eb15dc9380e69804889`
  (pinned in `build.rs`).

To update to a new CODATA adjustment: replace the file, update both hashes,
and review every test failure as a real change in a constant.
