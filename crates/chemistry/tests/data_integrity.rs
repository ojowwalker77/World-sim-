//! The vendored GRI-Mech 3.0 files are exactly the published ones.

use sha2::{Digest, Sha256};
use worldsim_chemistry::mechanism::{GRI30_MECHANISM, GRI30_THERMO};
use worldsim_chemistry::transport::GRI30_TRANSPORT;

fn sha256(s: &str) -> String {
    Sha256::digest(s.as_bytes())
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect()
}

#[test]
fn vendored_files_are_unmodified() {
    assert_eq!(
        sha256(GRI30_MECHANISM),
        "a7726208619d27b50e43b9fb6b27dc0a737003c049cc79e0a849bc75301cd763"
    );
    assert_eq!(
        sha256(GRI30_THERMO),
        "8d918b771aa965fe05e8c8f1f7e926a5326ebc90e7fc923ce129dc118b634dcc"
    );
    assert_eq!(
        sha256(GRI30_TRANSPORT),
        "e2ef4437568311ad0ba6c2311a564966c9accb2b43ea3157b764c1e8febc5825"
    );
}
