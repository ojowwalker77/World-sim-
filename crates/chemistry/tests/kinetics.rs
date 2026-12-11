//! Kinetics verification against Cantera evaluating the same GRI-Mech 3.0
//! data (tools/oracles/chemistry_cantera.py): equilibrium constants,
//! forward and reverse rates of progress and net production rates at six
//! random states from 300 K to 3200 K and 0.1 atm to 20 atm, covering
//! elementary, third-body, Lindemann and Troe falloff, duplicate and
//! irreversible reactions.

mod common;
use worldsim_chemistry::Mechanism;

fn close(a: f64, b: f64, rel: f64, abs: f64) -> bool {
    (a - b).abs() <= rel * a.abs().max(b.abs()) + abs
}

#[test]
fn rates_match_cantera() {
    let m = Mechanism::gri30();
    let recs = common::records(include_str!("data/kinetics_gri30_cantera.txt"), "state");
    assert_eq!(recs.len(), 6);
    for rec in &recs {
        let t = rec.header_f64(0);
        let p = rec.header_f64(1);
        let x = rec.row("X");
        let c = m.concentrations_x(t, p, x);
        let kc = m.equilibrium_constants(t);
        let (qf, qr, _) = m.rates_of_progress(t, &c);
        let mut w = vec![0.0; m.n_species()];
        m.net_production_rates(t, &c, &mut w);

        for (i, r) in m.reactions.iter().enumerate() {
            if r.reversible {
                assert!(
                    close(kc[i], rec.row("Kc")[i], 1e-10, 0.0),
                    "T={t} Kc {}: {} vs {}",
                    r.equation,
                    kc[i],
                    rec.row("Kc")[i]
                );
            }
            // Rates of progress span hundreds of orders of magnitude between
            // reactions; compare each relative to itself, with an absolute
            // floor far below any rate that matters.
            assert!(
                close(qf[i], rec.row("qf")[i], 1e-10, 1e-200),
                "T={t} qf {}: {} vs {}",
                r.equation,
                qf[i],
                rec.row("qf")[i]
            );
            assert!(
                close(qr[i], rec.row("qr")[i], 1e-10, 1e-200),
                "T={t} qr {}: {} vs {}",
                r.equation,
                qr[i],
                rec.row("qr")[i]
            );
        }
        // Net production rates are differences of large terms; compare them
        // relative to the largest gross rate at this state.
        let scale = qf.iter().chain(&qr).fold(0.0f64, |s, v| s.max(v.abs()));
        for (k, s) in m.species.iter().enumerate() {
            assert!(
                (w[k] - rec.row("wdot")[k]).abs() <= 1e-10 * scale,
                "T={t} wdot {}: {} vs {}",
                s.name,
                w[k],
                rec.row("wdot")[k]
            );
        }
    }
}
