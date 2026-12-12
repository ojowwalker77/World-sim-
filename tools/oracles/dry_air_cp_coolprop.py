# Ideal-gas isobaric heat capacity of air (Lemmon et al. 2000 pseudo-pure
# air, CoolProp 'Air', 'Cp0mass') for tests/earth.rs.
import CoolProp.CoolProp as CP

for T in (200, 250, 273.15, 300, 310):
    print(T, repr(CP.PropsSI("Cp0mass", "T", T, "P", 1e5, "Air")))
