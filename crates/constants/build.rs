//! Generates the CODATA 2022 table from the vendored NIST file.
//!
//! The source file is the NIST "allascii.txt" listing of the 2022 CODATA
//! recommended values (https://physics.nist.gov/cuu/Constants/Table/allascii.txt),
//! with trailing whitespace stripped from each line. Its SHA-256 is pinned
//! below, so any edit to the data fails the build instead of silently
//! changing a constant.

use sha2::{Digest, Sha256};
use std::{env, fmt::Write as _, fs, path::PathBuf};

const DATA: &str = "data/codata-2022-allascii.txt";
/// SHA-256 of the vendored file (NIST file, trailing whitespace stripped).
const DATA_SHA256: &str = "6640cea703261eb691fd9c61d421791c6ed585fd5b1b4eb15dc9380e69804889";

/// Fixed column starts in the NIST listing.
const COL_VALUE: usize = 60;
const COL_UNCERTAINTY: usize = 85;
const COL_UNIT: usize = 110;

fn main() {
    println!("cargo:rerun-if-changed={DATA}");
    println!("cargo:rerun-if-changed=build.rs");

    let bytes = fs::read(DATA).expect("read vendored CODATA file");
    let digest = Sha256::digest(&bytes);
    let hex: String = digest.iter().fold(String::new(), |mut s, b| {
        let _ = write!(s, "{b:02x}");
        s
    });
    assert_eq!(
        hex, DATA_SHA256,
        "{DATA} does not match the pinned NIST CODATA 2022 file"
    );

    let text = std::str::from_utf8(&bytes).expect("CODATA file is ASCII");
    assert!(
        text.contains("2022 CODATA adjustment"),
        "not the 2022 adjustment"
    );

    let mut lines = text.lines();
    lines
        .by_ref()
        .find(|l| l.starts_with("-----"))
        .expect("header rule");

    let mut out = String::new();
    out.push_str("/// All 2022 CODATA recommended values, in NIST listing order.\n");
    out.push_str("pub static CODATA_2022: &[Constant] = &[\n");
    let mut count = 0usize;
    for line in lines.filter(|l| !l.trim().is_empty()) {
        let field = |a: usize, b: usize| -> &str {
            let end = b.min(line.len());
            if a >= end {
                ""
            } else {
                line[a..end].trim()
            }
        };
        for col in [COL_VALUE, COL_UNCERTAINTY, COL_UNIT] {
            if line.len() > col {
                assert_eq!(
                    line.as_bytes()[col - 1],
                    b' ',
                    "column boundary {col} not blank in line: {line}"
                );
            }
        }
        let name = field(0, COL_VALUE);
        let value_raw = field(COL_VALUE, COL_UNCERTAINTY);
        let unc_raw = field(COL_UNCERTAINTY, COL_UNIT);
        let unit = field(COL_UNIT, usize::MAX);

        let truncated = value_raw.contains("...");
        let value_text = clean_number(value_raw);
        let value: f64 = value_text
            .parse()
            .unwrap_or_else(|e| panic!("bad value {value_raw:?} for {name}: {e}"));
        let (exact, unc_text) = if unc_raw == "(exact)" {
            (true, "0".to_string())
        } else {
            (false, clean_number(unc_raw))
        };
        let uncertainty: f64 = unc_text
            .parse()
            .unwrap_or_else(|e| panic!("bad uncertainty {unc_raw:?} for {name}: {e}"));
        let resolution = last_digit_resolution(&value_text);

        writeln!(
            out,
            "    Constant {{ name: {name:?}, value: {value:e}, value_text: {value_text:?}, \
             uncertainty: {uncertainty:e}, exact: {exact}, truncated: {truncated}, \
             resolution: {resolution:e}, unit: {unit:?} }},"
        )
        .unwrap();
        count += 1;
    }
    out.push_str("];\n");
    writeln!(
        out,
        "/// Number of entries in the NIST listing.\npub const CODATA_2022_LEN: usize = {count};"
    )
    .unwrap();

    let dest = PathBuf::from(env::var("OUT_DIR").unwrap()).join("codata_2022.rs");
    fs::write(dest, out).expect("write generated table");
}

/// "6.644 657 3450 e-27" -> "6.6446573450e-27"; "1.054 571 817... e-34" -> "1.054571817e-34".
fn clean_number(s: &str) -> String {
    let s = s.replace("...", "");
    let mut parts = s.split(" e");
    let mantissa: String = parts
        .next()
        .unwrap()
        .chars()
        .filter(|c| *c != ' ')
        .collect();
    match parts.next() {
        Some(exp) => format!("{mantissa}e{}", exp.trim()),
        None => mantissa,
    }
}

/// Value of one unit in the last printed digit, e.g. "6.67430e-11" -> 1e-16.
fn last_digit_resolution(text: &str) -> f64 {
    let (mantissa, exp) = match text.split_once('e') {
        Some((m, e)) => (m, e.parse::<i32>().unwrap()),
        None => (text, 0),
    };
    let decimals = mantissa.split_once('.').map_or(0, |(_, f)| f.len() as i32);
    10f64.powi(exp - decimals)
}
