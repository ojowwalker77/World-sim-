//! Reference functions shared by the radiation verification tests.
#![allow(dead_code)]

/// Exponential integral E₁(x), x > 0: power series (A&S 5.1.11) for x ≤ 1,
/// continued fraction (A&S 5.1.22, modified Lentz) above.
pub fn e1(x: f64) -> f64 {
    assert!(x > 0.0);
    if x <= 1.0 {
        let euler = 0.577_215_664_901_532_9;
        let mut sum = 0.0;
        let mut term = 1.0;
        for k in 1..60 {
            term *= -x / k as f64;
            sum -= term / k as f64;
        }
        -euler - x.ln() + sum
    } else {
        let tiny = 1e-300;
        let mut b = x + 1.0;
        let mut c = 1.0 / tiny;
        let mut d = 1.0 / b;
        let mut h = d;
        for i in 1..300 {
            let a = -((i * i) as f64);
            b += 2.0;
            d = 1.0 / (a * d + b);
            c = b + a / c;
            let del = c * d;
            h *= del;
            if (del - 1.0).abs() < 1e-16 {
                break;
            }
        }
        h * (-x).exp()
    }
}

/// E₃(x) = ½[e^{−x}(1 − x) + x² E₁(x)] (A&S 5.1.14 recurrence), E₃(0) = ½.
pub fn e3(x: f64) -> f64 {
    if x == 0.0 {
        return 0.5;
    }
    0.5 * ((-x).exp() * (1.0 - x) + x * x * e1(x))
}
