//! Reader for reaction mechanisms and thermodynamic data in CHEMKIN-II
//! format.
//!
//! Format reference: R. J. Kee, F. M. Rupley & J. A. Miller, *CHEMKIN-II: A
//! Fortran Chemical Kinetics Package for the Analysis of Gas-Phase Chemical
//! Kinetics*, Sandia report SAND89-8009 (1989), ch. IV (mechanism input)
//! and Table II (thermodynamic data format).
//!
//! Units in the file are converted to SI on reading: pre-exponential
//! factors from cm³ mol⁻¹ (to the power order − 1) s⁻¹ to m³ mol⁻¹ …, and
//! activation energies from the declared energy unit (default cal mol⁻¹,
//! the thermochemical calorie, exactly 4.184 J, NIST SP 811 (2008)
//! App. B.8) to J mol⁻¹.
//!
//! Supported: elementary, third-body (+M) and falloff (+M)/(+species)
//! reactions with Lindemann or Troe broadening, collision efficiencies,
//! DUPLICATE and REV. Anything else (SRI, PLOG, CHEB, FORD, …) is an error
//! rather than being silently ignored.

use crate::elements::{element, Element};
use crate::mechanism::{Arrhenius, Collider, Mechanism, RateLaw, Reaction, Species, Troe};
use crate::thermo::{gas_constant, Nasa7};
use std::fmt;

/// Thermochemical calorie in joules (exact by definition).
pub const CALORIE_TH: f64 = 4.184;

/// A problem in the input, with its 1-based line number (0 if not tied to
/// one line).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ParseError {
    /// Line number in the file where the problem was found.
    pub line: usize,
    /// What is wrong.
    pub message: String,
}

impl fmt::Display for ParseError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "line {}: {}", self.line, self.message)
    }
}

impl std::error::Error for ParseError {}

fn err<T>(line: usize, message: impl Into<String>) -> Result<T, ParseError> {
    Err(ParseError {
        line,
        message: message.into(),
    })
}

/// One species record of a thermodynamic data file.
#[derive(Debug, Clone, PartialEq)]
pub struct ThermoEntry {
    /// Species name.
    pub name: String,
    /// (element symbol, atoms per molecule).
    pub composition: Vec<(String, f64)>,
    /// Phase letter (G = gas).
    pub phase: char,
    /// The polynomial.
    pub nasa: Nasa7,
}

fn number(s: &str, line: usize) -> Result<f64, ParseError> {
    let t = s.trim().replace(['D', 'd'], "E");
    t.parse::<f64>()
        .or_else(|_| err(line, format!("cannot read number {:?}", s.trim())))
}

fn strip_comment(l: &str) -> &str {
    match l.find('!') {
        Some(i) => &l[..i],
        None => l,
    }
}

/// Reads the THERMO section(s) of `text` (a thermodynamic data file, or a
/// mechanism with an embedded THERMO section).
pub fn parse_thermo(text: &str) -> Result<Vec<ThermoEntry>, ParseError> {
    let lines: Vec<&str> = text.lines().collect();
    let mut i = 0;
    let mut out = Vec::new();
    while i < lines.len() {
        let kw = strip_comment(lines[i]).trim().to_ascii_uppercase();
        if !kw.starts_with("THER") {
            i += 1;
            continue;
        }
        i += 1;
        // Global temperature ranges: T_low, T_mid, T_high.
        let mut t_mid_default = 1000.0;
        while i < lines.len() {
            let l = strip_comment(lines[i]).trim();
            if l.is_empty() {
                i += 1;
                continue;
            }
            let toks: Vec<&str> = l.split_whitespace().collect();
            if toks.len() == 3 && toks.iter().all(|t| number(t, i + 1).is_ok()) {
                t_mid_default = number(toks[1], i + 1)?;
                i += 1;
            }
            break;
        }
        let mut record: Vec<(usize, &str)> = Vec::new();
        while i < lines.len() {
            let raw = lines[i];
            let trimmed = raw.trim();
            i += 1;
            if trimmed.is_empty() || trimmed.starts_with('!') {
                continue;
            }
            if trimmed.to_ascii_uppercase().starts_with("END") {
                break;
            }
            record.push((i, raw));
            if record.len() == 4 {
                out.push(thermo_record(&record, t_mid_default)?);
                record.clear();
            }
        }
        if !record.is_empty() {
            return err(record[0].0, "incomplete thermodynamic record");
        }
    }
    Ok(out)
}

fn field(l: &str, a: usize, b: usize) -> &str {
    let b = b.min(l.len());
    if a >= b {
        ""
    } else {
        &l[a..b]
    }
}

fn thermo_record(rec: &[(usize, &str)], t_mid_default: f64) -> Result<ThermoEntry, ParseError> {
    let (ln, l1) = rec[0];
    if !l1.is_ascii() {
        return err(ln, "non-ASCII thermodynamic record");
    }
    let name = field(l1, 0, 18)
        .split_whitespace()
        .next()
        .ok_or(ParseError {
            line: ln,
            message: "missing species name".into(),
        })?
        .to_string();
    let mut composition = Vec::new();
    for k in 0..4 {
        let f = field(l1, 24 + 5 * k, 29 + 5 * k);
        let sym = field(f, 0, 2).trim();
        let cnt = field(f, 2, 5).trim();
        if sym.is_empty() || cnt.is_empty() {
            continue;
        }
        let n = number(cnt, ln)?;
        if n != 0.0 {
            composition.push((sym.to_string(), n));
        }
    }
    let phase = field(l1, 44, 45).chars().next().unwrap_or(' ');
    let temps: Vec<&str> = field(l1, 45, 79).split_whitespace().collect();
    let (t_min, t_max, t_mid) = match temps.len() {
        2 => (number(temps[0], ln)?, number(temps[1], ln)?, t_mid_default),
        3 => (
            number(temps[0], ln)?,
            number(temps[1], ln)?,
            number(temps[2], ln)?,
        ),
        _ => return err(ln, "expected T_low T_high [T_mid] in columns 46-78"),
    };
    let mut c = Vec::with_capacity(15);
    for &(n, l) in &rec[1..] {
        for k in 0..5 {
            let f = field(l, 15 * k, 15 * k + 15);
            if f.trim().is_empty() {
                continue;
            }
            c.push(number(f, n)?);
        }
    }
    if c.len() != 14 {
        return err(
            ln,
            format!("expected 14 coefficients for {name}, found {}", c.len()),
        );
    }
    let mut high = [0.0; 7];
    let mut low = [0.0; 7];
    high.copy_from_slice(&c[0..7]);
    low.copy_from_slice(&c[7..14]);
    Ok(ThermoEntry {
        name,
        composition,
        phase,
        nasa: Nasa7 {
            t_min,
            t_mid,
            t_max,
            low,
            high,
        },
    })
}

#[derive(Clone, Copy)]
enum EnergyUnit {
    Calorie,
    Kilocalorie,
    Joule,
    Kilojoule,
    Kelvin,
}

impl EnergyUnit {
    fn to_si(self, v: f64) -> f64 {
        match self {
            EnergyUnit::Calorie => v * CALORIE_TH,
            EnergyUnit::Kilocalorie => v * 1000.0 * CALORIE_TH,
            EnergyUnit::Joule => v,
            EnergyUnit::Kilojoule => v * 1000.0,
            EnergyUnit::Kelvin => v * gas_constant(),
        }
    }
}

/// Converts CHEMKIN (cm, mol, s) Arrhenius parameters for a rate
/// coefficient of the given reaction order to SI.
fn arrhenius_si(a: f64, b: f64, e: f64, order: f64, unit: EnergyUnit) -> Arrhenius {
    Arrhenius {
        a: a * 1e-6f64.powf(order - 1.0),
        b,
        ea: unit.to_si(e),
    }
}

struct RawReaction {
    line: usize,
    equation: String,
    reactants: Vec<(usize, f64)>,
    products: Vec<(usize, f64)>,
    reversible: bool,
    third_body: bool,
    falloff: Option<Option<usize>>,
    abe: [f64; 3],
    low: Option<[f64; 3]>,
    troe: Option<Troe>,
    rev: Option<[f64; 3]>,
    efficiencies: Vec<(usize, f64)>,
    duplicate: bool,
}

/// Parses a mechanism. Thermodynamic data come from a THERMO section in
/// `mechanism` and/or from the separate file `thermo`; entries in the
/// mechanism take precedence.
///
/// `reference_pressure` is the standard-state pressure p° (Pa) of the
/// thermodynamic data. The format does not record it: CHEMKIN-II assumes
/// 1 atm ([`crate::thermo::standard_atmosphere`]); data fitted to modern
/// tables are on 1 bar ([`crate::thermo::standard_state_pressure`]).
pub fn parse(
    mechanism: &str,
    thermo: Option<&str>,
    reference_pressure: f64,
) -> Result<Mechanism, ParseError> {
    let lines: Vec<&str> = mechanism.lines().collect();
    let mut elements: Vec<&'static Element> = Vec::new();
    let mut species_names: Vec<String> = Vec::new();
    let mut i = 0;

    // ELEMENTS and SPECIES blocks.
    let mut block: Option<&str> = None;
    let mut reactions_start = None;
    let mut unit = EnergyUnit::Calorie;
    while i < lines.len() {
        let ln = i + 1;
        let l = strip_comment(lines[i]).trim().to_string();
        i += 1;
        if l.is_empty() {
            continue;
        }
        let mut toks: Vec<String> = l.split_whitespace().map(str::to_string).collect();
        if block.is_none() {
            let kw = toks[0].to_ascii_uppercase();
            if kw.starts_with("ELEM") {
                block = Some("ELEM");
            } else if kw.starts_with("SPEC") {
                block = Some("SPEC");
            } else if kw.starts_with("THER") {
                block = Some("THER");
            } else if kw.starts_with("REAC") {
                for t in &toks[1..] {
                    unit = match t.to_ascii_uppercase().as_str() {
                        "CAL/MOLE" => EnergyUnit::Calorie,
                        "KCAL/MOLE" => EnergyUnit::Kilocalorie,
                        "JOULES/MOLE" => EnergyUnit::Joule,
                        "KJOULES/MOLE" => EnergyUnit::Kilojoule,
                        "KELVINS" => EnergyUnit::Kelvin,
                        "MOLES" => unit,
                        other => return err(ln, format!("unsupported REACTIONS unit {other}")),
                    };
                }
                reactions_start = Some(i);
                break;
            } else {
                return err(ln, format!("unexpected line outside a block: {l}"));
            }
            toks.remove(0);
        }
        for t in toks {
            if t.eq_ignore_ascii_case("END") {
                block = None;
                break;
            }
            match block {
                Some("ELEM") => {
                    if t.contains('/') {
                        return err(ln, "element weights given in the file are not supported");
                    }
                    let e = element(&t).ok_or(ParseError {
                        line: ln,
                        message: format!("element {t} is not in the atomic-weight table"),
                    })?;
                    if !elements.iter().any(|x| x.symbol == e.symbol) {
                        elements.push(e);
                    }
                }
                Some("SPEC") if !species_names.contains(&t) => species_names.push(t),
                _ => {}
            }
        }
    }

    // Thermodynamic data.
    let mut entries = parse_thermo(mechanism)?;
    if let Some(th) = thermo {
        for e in parse_thermo(th)? {
            if !entries.iter().any(|x| x.name == e.name) {
                entries.push(e);
            }
        }
    }
    let mut species = Vec::with_capacity(species_names.len());
    for name in &species_names {
        let e = entries.iter().find(|e| &e.name == name).ok_or(ParseError {
            line: 0,
            message: format!("no thermodynamic data for species {name}"),
        })?;
        if e.phase != 'G' && e.phase != 'g' {
            return err(
                0,
                format!("species {name} is not a gas (phase {})", e.phase),
            );
        }
        let mut composition = Vec::new();
        let mut molar_mass = 0.0;
        for (sym, n) in &e.composition {
            let idx = elements
                .iter()
                .position(|x| x.symbol.eq_ignore_ascii_case(sym))
                .ok_or(ParseError {
                    line: 0,
                    message: format!("species {name} contains undeclared element {sym}"),
                })?;
            composition.push((idx, *n));
            molar_mass += n * elements[idx].molar_mass_si();
        }
        species.push(Species {
            name: name.clone(),
            composition,
            molar_mass,
            thermo: e.nasa,
        });
    }

    // Reactions.
    let mut raw: Vec<RawReaction> = Vec::new();
    if let Some(start) = reactions_start {
        for (k, line) in lines.iter().enumerate().skip(start) {
            let ln = k + 1;
            let l = strip_comment(line).trim();
            if l.is_empty() {
                continue;
            }
            if l.eq_ignore_ascii_case("END") {
                break;
            }
            if l.contains('=') {
                raw.push(reaction_line(l, ln, &species_names)?);
            } else {
                let r = raw.last_mut().ok_or(ParseError {
                    line: ln,
                    message: "auxiliary data before any reaction".into(),
                })?;
                auxiliary_line(l, ln, r, &species_names)?;
            }
        }
    }

    let n_sp = species.len();
    let mut reactions = Vec::with_capacity(raw.len());
    for r in raw {
        let order_f: f64 = r.reactants.iter().map(|x| x.1).sum();
        let order_r: f64 = r.products.iter().map(|x| x.1).sum();
        let mixture = || {
            let mut eff = vec![1.0; n_sp];
            for &(k, e) in &r.efficiencies {
                eff[k] = e;
            }
            Collider::Mixture(eff)
        };
        let [a, b, e] = r.abe;
        let rate = match r.falloff {
            Some(coll) => {
                let low = r.low.ok_or(ParseError {
                    line: r.line,
                    message: "falloff reaction without LOW parameters".into(),
                })?;
                if coll.is_some() && !r.efficiencies.is_empty() {
                    return err(r.line, "efficiencies given for a single-species collider");
                }
                RateLaw::Falloff {
                    high: arrhenius_si(a, b, e, order_f, unit),
                    low: arrhenius_si(low[0], low[1], low[2], order_f + 1.0, unit),
                    troe: r.troe,
                    collider: match coll {
                        Some(k) => Collider::Species(k),
                        None => mixture(),
                    },
                }
            }
            None if r.third_body => RateLaw::ThreeBody {
                k: arrhenius_si(a, b, e, order_f + 1.0, unit),
                collider: mixture(),
            },
            None => {
                if r.low.is_some() || r.troe.is_some() {
                    return err(r.line, "LOW/TROE given for a reaction without (+M)");
                }
                if !r.efficiencies.is_empty() {
                    return err(r.line, "efficiencies given for a reaction without M");
                }
                RateLaw::Elementary(arrhenius_si(a, b, e, order_f, unit))
            }
        };
        let extra = if r.third_body { 1.0 } else { 0.0 };
        let reverse = match r.rev {
            Some(_) if r.falloff.is_some() => {
                return err(r.line, "REV with a falloff reaction is not supported");
            }
            Some([a, b, e]) => {
                if !r.reversible {
                    return err(r.line, "REV given for an irreversible reaction");
                }
                Some(arrhenius_si(a, b, e, order_r + extra, unit))
            }
            None => None,
        };
        reactions.push(Reaction {
            equation: r.equation,
            reactants: r.reactants,
            products: r.products,
            reversible: r.reversible,
            rate,
            reverse,
            duplicate: r.duplicate,
        });
    }

    let mech = Mechanism {
        elements,
        species,
        reactions,
        reference_pressure,
    };
    check_balance(&mech)?;
    Ok(mech)
}

/// Every reaction must conserve every element exactly.
fn check_balance(m: &Mechanism) -> Result<(), ParseError> {
    for r in &m.reactions {
        let mut bal = vec![0.0; m.elements.len()];
        for &(k, nu) in &r.reactants {
            for &(e, n) in &m.species[k].composition {
                bal[e] -= nu * n;
            }
        }
        for &(k, nu) in &r.products {
            for &(e, n) in &m.species[k].composition {
                bal[e] += nu * n;
            }
        }
        if bal.iter().any(|b| b.abs() > 1e-12) {
            return err(
                0,
                format!("reaction {} is not element-balanced", r.equation),
            );
        }
    }
    Ok(())
}

fn reaction_line(l: &str, ln: usize, names: &[String]) -> Result<RawReaction, ParseError> {
    let toks: Vec<&str> = l.split_whitespace().collect();
    if toks.len() < 4 {
        return err(ln, "expected: equation A b E");
    }
    let n = toks.len();
    let abe = [
        number(toks[n - 3], ln)?,
        number(toks[n - 2], ln)?,
        number(toks[n - 1], ln)?,
    ];
    let equation: String = toks[..n - 3].concat();
    let (lhs, rhs, reversible) = if let Some(p) = equation.find("<=>") {
        (&equation[..p], &equation[p + 3..], true)
    } else if let Some(p) = equation.find("=>") {
        (&equation[..p], &equation[p + 2..], false)
    } else if let Some(p) = equation.find('=') {
        (&equation[..p], &equation[p + 1..], true)
    } else {
        return err(ln, "no reaction arrow");
    };
    let (lhs, fl) = strip_falloff(lhs, names);
    let (rhs, fr) = strip_falloff(rhs, names);
    if fl != fr {
        return err(ln, "falloff (+M) must appear on both sides");
    }
    let (reactants, ml) = side(&lhs, names, ln)?;
    let (products, mr) = side(&rhs, names, ln)?;
    if ml != mr {
        return err(ln, "third body M must appear on both sides");
    }
    if ml && fl.is_some() {
        return err(ln, "both +M and (+M) in one reaction");
    }
    Ok(RawReaction {
        line: ln,
        equation: toks[..n - 3].join(" "),
        reactants,
        products,
        reversible,
        third_body: ml,
        falloff: fl,
        abe,
        low: None,
        troe: None,
        rev: None,
        efficiencies: Vec::new(),
        duplicate: false,
    })
}

/// Removes a "(+M)" or "(+species)" falloff marker. Returns the remaining
/// text and Some(None) for (+M), Some(Some(k)) for (+species k).
fn strip_falloff(s: &str, names: &[String]) -> (String, Option<Option<usize>>) {
    let mut start = 0;
    while let Some(p) = s[start..].find("(+") {
        let p = start + p;
        if let Some(q) = s[p..].find(')') {
            let inner = &s[p + 2..p + q];
            let rest = format!("{}{}", &s[..p], &s[p + q + 1..]);
            if inner.eq_ignore_ascii_case("M") {
                return (rest, Some(None));
            }
            if let Some(k) = names.iter().position(|n| n == inner) {
                return (rest, Some(Some(k)));
            }
        }
        start = p + 2;
    }
    (s.to_string(), None)
}

/// Parses "2O+M" into [(O, 2)] and a third-body flag.
#[allow(clippy::type_complexity)]
fn side(s: &str, names: &[String], ln: usize) -> Result<(Vec<(usize, f64)>, bool), ParseError> {
    let mut out: Vec<(usize, f64)> = Vec::new();
    let mut third_body = false;
    let mut pos = 0;
    let b = s.as_bytes();
    while pos < s.len() {
        let rest = &s[pos..];
        // Longest species name at this position that ends a term.
        let ends_term = |len: usize| len == rest.len() || b[pos + len] == b'+';
        let find = |r: &str, off: usize| -> Option<(usize, usize)> {
            names
                .iter()
                .enumerate()
                .filter(|(_, n)| r.starts_with(n.as_str()) && ends_term(off + n.len()))
                .max_by_key(|(_, n)| n.len())
                .map(|(k, n)| (k, n.len()))
        };
        let (coef, k, len) = if let Some((k, len)) = find(rest, 0) {
            (1.0, Some(k), len)
        } else {
            let digits = rest
                .bytes()
                .take_while(|c| c.is_ascii_digit() || *c == b'.')
                .count();
            if digits > 0 {
                let c = number(&rest[..digits], ln)?;
                match find(&rest[digits..], digits) {
                    Some((k, len)) => (c, Some(k), digits + len),
                    None => return err(ln, format!("unknown species in {s:?}")),
                }
            } else if rest.starts_with(['M', 'm']) && ends_term(1) {
                (1.0, None, 1)
            } else {
                return err(ln, format!("unknown species in {s:?}"));
            }
        };
        match k {
            Some(k) => match out.iter_mut().find(|(j, _)| *j == k) {
                Some(e) => e.1 += coef,
                None => out.push((k, coef)),
            },
            None => {
                if third_body {
                    return err(ln, "M appears twice on one side");
                }
                third_body = true;
            }
        }
        pos += len;
        if pos < s.len() {
            pos += 1; // the '+'
        }
    }
    if out.is_empty() {
        return err(ln, "empty side of a reaction");
    }
    Ok((out, third_body))
}

fn values(v: &str, ln: usize) -> Result<Vec<f64>, ParseError> {
    v.split_whitespace().map(|t| number(t, ln)).collect()
}

fn auxiliary_line(
    l: &str,
    ln: usize,
    r: &mut RawReaction,
    names: &[String],
) -> Result<(), ParseError> {
    let mut rest = l.trim();
    while !rest.is_empty() {
        let upper = rest.to_ascii_uppercase();
        if upper.starts_with("DUPLICATE") || upper.starts_with("DUP") && !rest.contains('/') {
            r.duplicate = true;
            let skip = if upper.starts_with("DUPLICATE") { 9 } else { 3 };
            rest = rest[skip..].trim_start();
            continue;
        }
        let Some(p) = rest.find('/') else {
            return err(ln, format!("cannot read auxiliary data {rest:?}"));
        };
        let key = rest[..p].trim();
        let after = &rest[p + 1..];
        let Some(q) = after.find('/') else {
            return err(ln, "unterminated /.../ value");
        };
        let v = &after[..q];
        rest = after[q + 1..].trim_start();
        let triple = |v: &str| -> Result<[f64; 3], ParseError> {
            let x = values(v, ln)?;
            if x.len() != 3 {
                return err(ln, format!("{key} needs 3 values"));
            }
            Ok([x[0], x[1], x[2]])
        };
        match key.to_ascii_uppercase().as_str() {
            "LOW" => r.low = Some(triple(v)?),
            "REV" => r.rev = Some(triple(v)?),
            "TROE" => {
                let x = values(v, ln)?;
                if x.len() != 3 && x.len() != 4 {
                    return err(ln, "TROE needs 3 or 4 values");
                }
                r.troe = Some(Troe {
                    alpha: x[0],
                    t3: x[1],
                    t1: x[2],
                    t2: x.get(3).copied(),
                });
            }
            "SRI" | "PLOG" | "CHEB" | "FORD" | "RORD" | "HIGH" | "LT" | "RLT" | "UNITS"
            | "TDEP" | "EXCI" | "JAN" | "FIT1" | "MOME" | "XSMI" | "PCHEB" | "TCHEB" => {
                return err(ln, format!("auxiliary keyword {key} is not supported"));
            }
            _ => {
                let k = names.iter().position(|n| n == key).ok_or(ParseError {
                    line: ln,
                    message: format!("unknown species or keyword {key}"),
                })?;
                let x = values(v, ln)?;
                if x.len() != 1 {
                    return err(ln, "an efficiency needs exactly one value");
                }
                if !r.third_body && r.falloff.is_none() {
                    return err(ln, "efficiency given for a reaction without M");
                }
                r.efficiencies.push((k, x[0]));
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    const MINI: &str = "\
ELEMENTS H O AR END
SPECIES H2 H O O2 OH H2O HO2 AR END
REACTIONS
2O+M<=>O2+M     1.200E+17   -1.000   .00 ! comment
H2/ 2.40/ H2O/15.40/ AR/ .83/
H+O2(+AR)<=>HO2(+AR)   4.65E12  0.44  0.0
  LOW/ 6.366E+20 -1.72 524.8/
  TROE/ 0.5  1E-30  1E+30/
H+O2<=>O+OH   3.547e15  -0.406  1.6599E4
DUPLICATE
H+O2<=>O+OH   1.0e10  0.0  0.0
DUPLICATE
O+H2=>H+OH  3.87E4 2.7 6260.
END
";

    fn thermo() -> &'static str {
        crate::mechanism::GRI30_THERMO
    }

    #[test]
    fn parses_reaction_types_and_converts_units() {
        let m = parse(MINI, Some(thermo()), 1e5).unwrap();
        assert_eq!(m.elements.len(), 3);
        assert_eq!(m.species.len(), 8);
        assert_eq!(m.reactions.len(), 5);

        let r0 = &m.reactions[0];
        let o = m.species_index("O").unwrap();
        assert_eq!(r0.reactants, vec![(o, 2.0)]);
        match &r0.rate {
            RateLaw::ThreeBody { k, collider } => {
                // Order 3: cm⁶ mol⁻² s⁻¹ → m⁶ mol⁻² s⁻¹ is a factor 10⁻¹².
                assert!((k.a - 1.2e17 * 1e-12).abs() < 1e-3);
                let Collider::Mixture(eff) = collider else {
                    panic!()
                };
                assert_eq!(eff[m.species_index("H2O").unwrap()], 15.4);
                assert_eq!(eff[m.species_index("O2").unwrap()], 1.0);
            }
            other => panic!("{other:?}"),
        }

        match &m.reactions[1].rate {
            RateLaw::Falloff {
                high,
                low,
                troe,
                collider,
            } => {
                assert!((high.a - 4.65e12 * 1e-6).abs() < 1e-3);
                assert!((low.a - 6.366e20 * 1e-12).abs() < 1e-3);
                assert!((low.ea - 524.8 * 4.184).abs() < 1e-9);
                assert_eq!(troe.unwrap().t2, None);
                assert_eq!(*collider, Collider::Species(m.species_index("AR").unwrap()));
            }
            other => panic!("{other:?}"),
        }
        assert!(m.reactions[2].duplicate && m.reactions[3].duplicate);
        assert!(!m.reactions[4].reversible);
    }

    #[test]
    fn rejects_unbalanced_and_unknown() {
        let bad = MINI.replace("O+H2=>H+OH", "O+H2=>H+H2O");
        assert!(parse(&bad, Some(thermo()), 1e5).is_err());
        let bad = MINI.replace("O+H2=>H+OH", "O+XX=>H+OH");
        assert!(parse(&bad, Some(thermo()), 1e5).is_err());
        let bad = MINI.replace("DUPLICATE\nO+H2", "PLOG/ 1.0 1.0 0.0 0.0/\nO+H2");
        assert!(parse(&bad, Some(thermo()), 1e5).is_err());
    }

    #[test]
    fn gri30_has_the_published_size() {
        let m = Mechanism::gri30();
        assert_eq!(m.elements.len(), 5);
        assert_eq!(m.species.len(), 53);
        assert_eq!(m.reactions.len(), 325);
        let dups = m.reactions.iter().filter(|r| r.duplicate).count();
        assert_eq!(dups, 6);
    }
}
