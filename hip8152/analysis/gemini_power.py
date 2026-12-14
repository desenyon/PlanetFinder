"""Compute mean speckle power in each 1000-frame Gemini cube."""

import bz2
import csv
import io
from concurrent.futures import ProcessPoolExecutor
from hashlib import md5
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.fft import fft2
from scipy.signal.windows import tukey


def power(row):
    path = Path("raw") / row["file"]
    out = path.with_suffix(".npz")
    if out.exists():
        return
    if md5(path.read_bytes()).hexdigest() != row["md5"]:
        raise ValueError(path)
    cube, h = fits.getdata(
        io.BytesIO(bz2.decompress(path.read_bytes())), header=True, memmap=False
    )
    assert cube.shape == (1000, 256, 256) and h["EXPTIME"] == 0.06
    assert h["OBJECT"] == row["object"] and h["DATE-OBS"] == "2019-10-15"
    window = tukey(256, 0.20).astype("f")
    ap = window[:, None] * window
    total = np.zeros((256, 256))
    for block in np.array_split(cube, 20):
        a = block.astype("f")
        sky = np.median(a[:, ::8, ::8], axis=(1, 2))
        p = abs(fft2((a - sky[:, None, None]) * ap)) ** 2
        total += p.sum(axis=0, dtype=float)
    np.savez(out, ps=total / len(cube))
    print(path, flush=True)


if __name__ == "__main__":
    with open("alopeke.tsv") as f, ProcessPoolExecutor(3) as pool:
        list(pool.map(power, csv.DictReader(f, delimiter="\t")))
