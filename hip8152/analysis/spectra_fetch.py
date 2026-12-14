"""Get full public ESO S1D spectra, with provenance checked against the header archive."""

from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import csv, hashlib
import requests
from astropy.io import fits

raw = Path("raw")


def acquire(row):
    name = row["file"].removesuffix(".head")
    path = raw / (name + ".s1d.fits")
    if path.exists():
        b = path.read_bytes()
    else:
        with requests.get(row["url"], auth=lambda req: req, timeout=150) as r:
            r.raise_for_status()
            b = r.content
    if hashlib.sha256(b).hexdigest() != expected[str(path)]:
        raise ValueError("Spectrum mismatch " + name)
    if hashlib.sha256(b[:400000]).hexdigest() != row["sha256"]:
        raise ValueError("Header mismatch " + name)
    if not path.exists():
        path.write_bytes(b)
    with fits.open(path) as h:
        assert h[0].header["INSTRUME"] == "ESPRESSO"
        print(name, len(h), h[1].data.shape, path.stat().st_size, flush=True)


if __name__ == "__main__":
    raw.mkdir(exist_ok=True)
    with open("sources.tsv") as f:
        files = [
            a for a in csv.DictReader(f, delimiter="\t") if a["file"].endswith(".head")
        ]
    expected = {
        path: digest
        for digest, path in (
            r.split() for r in Path("spectra.sha256").read_text().splitlines()
        )
    }
    assert len(files) == len(expected) == 26
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(acquire, files))
