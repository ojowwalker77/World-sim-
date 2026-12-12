"""Extract the dam-break (unsteady) free-surface profiles of the University
of Cordoba flume experiments used to validate worldsim_fluids::shallow_water.

Source: Cantero-Chinchilla, F. N. & Castro-Orgaz, O., "Experiments on hydraulic jumps
over uneven bed for turbulent flow modelling validation in river flow and
hydraulic structures", Zenodo, doi:10.5281/zenodo.10527310 (CC BY 4.0),
described in Sci. Data 11, 313 (2024), doi:10.1038/s41597-024-03135-0. Only the workbook
Package1/SCIDATA2024_UnsteadyExps_1_to_8_data.xlsx is read, by HTTP range
requests into the 2.5 GB zip, so the images are never downloaded.

Writes crates/fluids/tests/data/uco_dam_break.csv: experiment, t (s),
x (m), zs (m, free surface), zb (m, bed), for experiments 1-3 and 5-8 and
t = 1..5 s (before the wave reflected by the inlet tank reaches the measured
windows). Usage: python3 -I tools/fluids/fetch_uco_dam_break.py
"""
import hashlib, io, sys, urllib.request, zipfile, pathlib

URL = "https://zenodo.org/api/records/10581318/files/ROLLER_dataset.zip/content"
MEMBER = "Package1/SCIDATA2024_UnsteadyExps_1_to_8_data.xlsx"
OUT = pathlib.Path(__file__).resolve().parents[2] / "crates/fluids/tests/data/uco_dam_break.csv"


class Ranged(io.RawIOBase):
    def __init__(self, url):
        self.url, self.pos = url, 0
        head = urllib.request.urlopen(urllib.request.Request(url, method="HEAD"))
        self.size = int(head.headers["Content-Length"])

    def seekable(self):
        return True

    def readable(self):
        return True

    def tell(self):
        return self.pos

    def seek(self, off, whence=0):
        self.pos = [off, self.pos + off, self.size + off][whence]
        return self.pos

    def readinto(self, b):
        n = min(len(b), self.size - self.pos)
        if n <= 0:
            return 0
        req = urllib.request.Request(self.url, headers={"Range": f"bytes={self.pos}-{self.pos + n - 1}"})
        d = urllib.request.urlopen(req).read()
        b[: len(d)] = d
        self.pos += len(d)
        return len(d)


def main():
    import openpyxl

    raw = zipfile.ZipFile(io.BufferedReader(Ranged(URL), buffer_size=1 << 20)).read(MEMBER)
    sha = hashlib.sha256(raw).hexdigest()
    wb = openpyxl.load_workbook(io.BytesIO(raw), read_only=True, data_only=True)
    lines = [
        "# UCO flume dam-break experiments (Zenodo doi:10.5281/zenodo.10527310, CC BY 4.0)",
        f"# extracted from {MEMBER} (sha256 {sha}) by tools/fluids/fetch_uco_dam_break.py",
        "# experiment,t_s,x_m,zs_m,zb_m",
    ]
    for exp in (1, 2, 3, 5, 6, 7, 8):
        rows = list(wb[f"Exp{exp}"].iter_rows(values_only=True))
        hdr = rows[1]
        for c, label in enumerate(hdr):
            if not label:
                continue
            t = float(label.replace("t =", "").replace("s", ""))
            if not 1.0 <= t <= 5.0:
                continue
            for r in rows[3:]:
                if r[c] is None or r[c + 1] is None:
                    continue
                lines.append(f"{exp},{t:g},{r[c]:.7f},{r[c + 1]:.7f},{r[c + 2]:.7f}")
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text("\n".join(lines) + "\n")
    print(f"wrote {len(lines) - 3} points to {OUT}; source sha256 {sha}")


if __name__ == "__main__":
    sys.exit(main())
