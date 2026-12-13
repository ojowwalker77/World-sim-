use worldsim_thermo::humid_air::*;
fn main() {
    let mut t = 100.0;
    while t < 300.0 {
        let a = saturation_specific_humidity_si(t, 2500.0, false);
        let b = saturation_specific_humidity_si(t, 2500.0, true);
        let l = latent_heat_vaporization_si(t);
        let s = latent_heat_sublimation_si(t);
        if !(a.is_finite() && b.is_finite() && l.is_finite() && s.is_finite())
            || t < 160.0 && (t as i64) % 10 == 0
        {
            println!("{t:.1} qsl {a:e} qsi {b:e} Lv {l:e} Ls {s:e}");
        }
        t += 0.5;
    }
}
