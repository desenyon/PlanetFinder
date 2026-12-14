"""Offline-capable inventory, timebase and numerical checks before any timing fit."""

import argparse
import csv
import hashlib
from concurrent.futures import ThreadPoolExecutor
from importlib.metadata import version

import batman
import numpy as np
import rebound
from astropy.io import fits
from retrieve import raw, retrieve


def smoke():
    for k in [
        "numpy",
        "scipy",
        "astropy",
        "pandas",
        "batman-package",
        "rebound",
        "requests",
    ]:
        print(k, version(k))
    s = rebound.Simulation()
    s.units = ("day", "AU", "Msun")
    s.add(m=1.0)
    s.add(P=5.83)
    s.integrate(5.83 * 100)
    assert abs(s.particles[1].y) < 1e-9
    p = batman.TransitParams()
    p.per, p.t0, p.rp, p.a, p.inc, p.ecc, p.w = 5.83, 0.0, 0.02, 14.0, 90.0, 0.0, 90.0
    p.limb_dark = "uniform"
    p.u = []
    f = batman.TransitModel(p, np.array([-1.0, 0.0, 1.0])).light_curve(p)
    np.testing.assert_allclose(f, [1.0, 0.9996, 1.0], rtol=0, atol=1e-10)


def inputs():
    paths = []
    for name in ["sources.tsv", "cheops.tsv"]:
        with open(name) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                k = r["file"]
                if k.startswith("CH") or (
                    k.startswith("hip_s") and k.endswith("_lc.fits")
                ):
                    paths.append(r)
    assert len(paths) == len({r["file"] for r in paths}) == 10
    return paths


def verify(item, offline):
    path = raw / item["file"]
    if not path.exists() and not offline:
        retrieve(item)
    if (
        not path.is_file()
        or hashlib.sha256(path.read_bytes()).hexdigest() != item["sha256"]
    ):
        raise ValueError(f"Missing or changed input {path}")
    with fits.open(path) as f:
        h = f[1].header
        d = f[1].data
        if path.name.startswith("CH"):
            assert h.get("TARGNAME", f[0].header.get("TARGNAME")) == "TOI266"
            assert "barycentric" in h.comments["TTYPE3"].lower()
            t = d["BJD_TIME"] - 2457000
            good = (d["STATUS"] == 0) & (d["EVENT"] == 0)
        else:
            assert f[0].header["TICID"] == 164767175
            assert (
                h["TIMESYS"] == "TDB"
                and h["BJDREFI"] == 2457000
                and h["TIMEREF"] == "SOLARSYSTEM"
            )
            t = d["TIME"]
            good = d["QUALITY"] == 0
        t = t[np.isfinite(t) & good]
        assert np.diff(t).min() > 0 and 1300 < t[0] < t[-1] < 4400
        return path.name, len(t), t[0], t[-1]


def preflight(offline=False):
    smoke()
    raw.mkdir(exist_ok=True)
    with ThreadPoolExecutor(3) as pool:
        checked = list(pool.map(lambda r: verify(r, offline), inputs()))
    for name, n, t0, t1 in checked:
        print(name, n, round(t0, 4), round(t1, 4))
    print("Numerical controls passed. Verified all ten target files and time axes.")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--offline", action="store_true")
    args = p.parse_args()
    preflight(args.offline)
