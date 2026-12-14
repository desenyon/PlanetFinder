"""Verified inputs and common logarithmic wavelength grid for the blend search."""

import csv
from hashlib import sha256
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from retrieve import raw, retrieve
from scipy.ndimage import gaussian_filter1d
from scipy.signal import fftconvolve

SEARCH = ("tau", "HD192310", "GJ887")
INJECT = ("HD20794", "HD40307", "Barnard")
BANDS = ((4500, 5100), (5100, 5700))
PRIMARY = "HD69830"
PAD = 900
STEP = 0.5


def acquire():
    raw.mkdir(exist_ok=True)

    def check(path, digest):
        if sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(path)

    paths = []
    for line in Path("spectra.sha256").read_text().splitlines():
        digest, path = line.split()
        check(Path(path), digest)
        paths.append(Path(path))
    refs = {}
    with open("comparison.tsv") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            retrieve(row)
            p = raw / row["file"]
            check(p, row["sha256"])
            refs[p.stem] = p
    assert len(set(paths)) == 26 and set(refs) == set(SEARCH + INJECT + (PRIMARY,))
    return paths, refs


def read(path, grid):
    with fits.open(path) as f:
        h = f[0].header
        assert h["SPECSYS"] == "BARYCENT" and h["SPEC_RES"] == 140000
        assert h["INSTRUME"] == "ESPRESSO"
        d = f[1].data[0]
        i = np.searchsorted(d["WAVE"], grid[0])
        m = slice(i, i + len(grid))
        np.testing.assert_allclose(grid, d["WAVE"][m], rtol=0, atol=1e-7)
        y = d["FLUX"][m].astype(float)
        ok = (d["QUAL"][m] == 0) & np.isfinite(y) & (y > 0)
        assert ok.mean() > 0.995
        if not ok.all():
            y[~ok] = np.interp(np.where(~ok)[0], np.where(ok)[0], y[ok])
        # Remove the blaze/continuum on scales much broader than the lines.
        level = gaussian_filter1d(y, 100)
        y = y / level - 1
        return h.get("ESO QC BJD"), y


def corr(y, template, nlag):
    """Positive lag shifts the template to longer wavelengths."""
    assert len(template) == y.shape[-1] + 2 * PAD and nlag < PAD
    z = fftconvolve(np.atleast_2d(y), template[None, ::-1], axes=-1, mode="valid")
    return z[:, PAD - nlag : PAD + nlag + 1]


def prepare():
    paths, refs = acquire()
    wave = fits.getdata(paths[0])[0]["WAVE"]
    grid = wave[(wave > 4470) & (wave < 5730)]
    step = np.diff(np.log(grid)) * 299792.458
    assert abs(step.mean() - STEP) < 0.0001 and np.ptp(step) < 1e-6
    target = sorted(read(path, grid) for path in paths)
    t = np.array([row[0] for row in target]) - 2457000
    assert len(np.unique(t)) == 26
    y = np.array([row[1] for row in target])
    ref = {k: read(path, grid)[1] for k, path in refs.items()}
    result = []
    diagnostics = []
    for left, right in BANDS:
        a, b = np.searchsorted(grid, [left, right])
        flux = y[:, a:b]
        frame = flux.mean(axis=0)
        templates = {}
        for name, z in ref.items():
            spec = z[a - PAD : b + PAD]
            c = corr(frame, spec, 400)[0]
            j = c.argmax()
            assert 0 < j < len(c) - 1
            lag = (
                j - 400 + 0.5 * (c[j - 1] - c[j + 1]) / (c[j - 1] + c[j + 1] - 2 * c[j])
            )
            u = np.arange(a - PAD, b + PAD) - lag
            assert u.min() > 0 and u.max() < len(grid) - 1
            match = np.interp(u, np.arange(len(grid)), z)
            r = np.corrcoef(frame, match[PAD:-PAD])[0, 1]
            diagnostics.append(
                {"star": name, "start_A": left, "shift_kms": lag * STEP, "r": r}
            )
            templates[name] = match
        result.append((flux, templates))
    checks = pd.DataFrame(diagnostics)
    print(checks.round(4).to_string(index=False), flush=True)
    if checks.groupby("star").shift_kms.std().max() > 0.5 or checks.r.min() < 0.1:
        raise ValueError("Inconsistent comparison-star alignment")
    checks.to_csv("blend_alignment.csv", index=False, float_format="%.7g")
    return t, result


if __name__ == "__main__":
    prepare()
