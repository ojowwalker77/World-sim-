#!/usr/bin/env python3
"""Merge per-column outputs of examples/ckdmip_longwave.rs into one file.

Usage: merge_ckdmip_columns.py OUT FILE...   (each FILE from one run, any columns)
The header of the first file is kept; scenarios keep their order; columns
are sorted.
"""
import sys


def main(out, files):
    header, order, scale, rows = [], [], {}, {}
    for n, path in enumerate(files):
        cur = None
        for line in open(path):
            if line.startswith("#"):
                if n == 0:
                    header.append(line)
                continue
            tag, _, rest = line.partition(" ")
            if tag == "scenario":
                cur = rest.strip()
                if cur not in order:
                    order.append(cur)
                    rows[cur] = {}
            elif tag == "scale":
                scale[cur] = line
            else:
                col = int(rest.split()[0])
                rows[cur].setdefault(col, []).append(line)
    with open(out, "w") as f:
        f.writelines(header)
        for s in order:
            f.write(f"scenario {s}\n")
            f.write(scale[s])
            for col in sorted(rows[s]):
                f.writelines(rows[s][col])


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2:])
