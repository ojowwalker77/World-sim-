# Reference data

## horizons-2026-ssb-vectors.csv

- **What:** geometric state vectors (position, velocity) of the Sun, Mercury,
  Venus, Earth, Moon, and the Earth–Moon, Mars, Jupiter, Saturn, Uranus, Neptune and Pluto
  system barycenters, relative to the Solar System barycenter, ICRF axes,
  in km and km/s, every 73 days from 2026-01-01 00:00 to 2027-01-01 00:00 TDB.
- **Source:** NASA JPL Horizons API v1.2 (<https://ssd.jpl.nasa.gov/api/horizons.api>),
  ephemeris DE441, retrieved 2026-12-11. Query: `EPHEM_TYPE=VECTORS`,
  `CENTER=500@0`, `REF_PLANE=FRAME`, `REF_SYSTEM=ICRF`, `OUT_UNITS=KM-S`,
  `VEC_TABLE=2`, `TIME_TYPE=TDB`, `STEP_SIZE=73 d`.
- **Columns:** NAIF id, Julian date (TDB), x, y, z (km), vx, vy, vz (km/s),
  copied verbatim from the API's CSV output.
- **SHA-256:** `c8c3df16ead2e36913659b3e0c81b38f01ff2c987fb5d3126d2afb2fa9ffc427`
- **Reference:** Park et al., "The JPL Planetary and Lunar Ephemerides DE440 and DE441",
  Astron. J. 161:105 (2021).
