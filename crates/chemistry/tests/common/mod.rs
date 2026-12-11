//! Readers for the reference-data fixtures in `tests/data/`.
#![allow(dead_code)]

use std::collections::HashMap;

/// One record: a header line ("state …", "case …") and its tagged rows.
#[derive(Debug, Clone)]
pub struct Record {
    pub header: Vec<String>,
    pub rows: HashMap<String, Vec<f64>>,
}

impl Record {
    pub fn row(&self, tag: &str) -> &[f64] {
        self.rows
            .get(tag)
            .unwrap_or_else(|| panic!("missing row {tag}"))
    }
    pub fn header_f64(&self, i: usize) -> f64 {
        self.header[i].parse().unwrap()
    }
}

/// Splits a fixture into records, each starting at a line whose first word
/// is `start`.
pub fn records(text: &str, start: &str) -> Vec<Record> {
    let mut out: Vec<Record> = Vec::new();
    for line in text.lines() {
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let mut words = line.split_whitespace();
        let tag = words.next().unwrap().to_string();
        let rest: Vec<String> = words.map(str::to_string).collect();
        if tag == start {
            out.push(Record {
                header: rest,
                rows: HashMap::new(),
            });
        } else {
            let vals = rest.iter().map(|w| w.parse().unwrap()).collect();
            out.last_mut().expect("record start").rows.insert(tag, vals);
        }
    }
    out
}
