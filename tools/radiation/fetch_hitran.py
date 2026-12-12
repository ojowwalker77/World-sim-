#!/usr/bin/env python3
"""Download the HITRAN line lists used by worldsim-radiation.

HITRAN2024 (Gordon et al., JQSRT 109807 (2026),
doi:10.1016/j.jqsrt.2026.109807) is served by HITRANonline's line API
(https://hitran.org/lbl/api, the endpoint HAPI uses) as 160-character
.par records. The database is updated in place, so each file's SHA-256
and line count are recorded in crates/radiation/data/hitran/MANIFEST.txt;
a mirror of the exact files is attached to the repository release
"radiation-data-v1" (see crates/radiation/data/SOURCES.md).

The full lists are ~600 MB and are not committed. Each gas is fetched for
all its HITRAN isotopologues over 0-50 000 cm-1 in 2500 cm-1 chunks (the
API's Content-Length counts CRLF while the body has LF line ends, so
transfers are read to the end of stream and every record is checked to be
160 characters; a 404 means a chunk has no lines). Lines exactly on a
chunk's upper edge are taken from the next chunk.

Usage:
    python3 tools/radiation/fetch_hitran.py OUTDIR            # fetch and verify
    python3 tools/radiation/fetch_hitran.py OUTDIR --record   # (re)write manifest
    python3 tools/radiation/fetch_hitran.py OUTDIR --only n2  # one gas, verify
"""

import hashlib
import os
import subprocess
import sys
import time

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
MANIFEST = os.path.join(ROOT, "crates", "radiation", "data", "hitran", "MANIFEST.txt")

# Gas, HITRAN global isotopologue ids (all isotopologues in HITRAN2024).
GASES = [
    ("h2o", [1, 2, 3, 4, 5, 6, 129]),
    ("co2", [7, 8, 9, 10, 11, 12, 13, 14, 121, 15, 120, 122]),
    ("o3", [16, 17, 18, 19, 20]),
    ("n2o", [21, 22, 23, 24, 25]),
    ("ch4", [32, 33, 34, 35]),
    ("o2", [36, 37, 38]),
    ("n2", [69, 118]),
]
NU_MAX = 50000
CHUNK = 2500
URL = "https://hitran.org/lbl/api?iso_ids_list={ids}&numin={a}&numax={b}"


def fetch_chunk(ids, a, b, tmp):
    url = URL.format(ids=",".join(map(str, ids)), a=a, b=b)
    for attempt in range(6):
        if os.path.exists(tmp):
            os.remove(tmp)
        r = subprocess.run(
            ["curl", "-s", "-S", "--ignore-content-length", "-m", "1800",
             "-o", tmp, "-w", "%{http_code}", url],
            capture_output=True, text=True)
        code = r.stdout.strip()
        if code == "404":
            return []
        if code == "200":
            recs = open(tmp).read().splitlines()
            if all(len(x) == 160 for x in recs):
                return [x for x in recs if float(x[3:15]) < b]
        print(f"  retry {a}-{b}: http {code} {r.stderr.strip()}", file=sys.stderr)
        time.sleep(5 * (attempt + 1))
    raise RuntimeError(f"failed to fetch {url}")


def main():
    out = sys.argv[1]
    record = "--record" in sys.argv
    os.makedirs(out, exist_ok=True)
    only = sys.argv[sys.argv.index("--only") + 1] if "--only" in sys.argv else None
    rows = []
    for gas, ids in GASES:
        if only and gas != only:
            continue
        path = os.path.join(out, f"{gas}.par")
        recs = []
        for a in range(0, NU_MAX, CHUNK):
            recs += fetch_chunk(ids, a, a + CHUNK, path + ".part")
        nus = [float(x[3:15]) for x in recs]
        assert all(x <= y for x, y in zip(nus, nus[1:])), f"{gas}: not sorted"
        data = ("\n".join(recs) + "\n").encode()
        open(path, "wb").write(data)
        os.remove(path + ".part") if os.path.exists(path + ".part") else None
        digest = hashlib.sha256(data).hexdigest()
        rows.append(f"{gas}.par {len(recs)} {digest}")
        print(rows[-1])
    if record:
        with open(MANIFEST, "w") as fh:
            fh.write("# HITRAN2024 line lists fetched by tools/radiation/fetch_hitran.py\n")
            fh.write(f"# on {time.strftime('%Y-%m-%d')} (UTC); file lines sha256\n")
            fh.write("\n".join(rows) + "\n")
    else:
        want = {l.split()[0]: l.split()[1:] for l in open(MANIFEST) if not l.startswith("#")}
        bad = [r for r in rows if want.get(r.split()[0]) != r.split()[1:]]
        assert rows, "nothing fetched"
        if bad:
            sys.exit("HITRAN has changed since the manifest; differing: " + ", ".join(bad))
        print("all files match the manifest")


if __name__ == "__main__":
    main()
