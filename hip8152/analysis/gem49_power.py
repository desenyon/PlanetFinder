"""Verify the 2019 and 2020 Gemini cubes, then reduce their alternating frames separately."""

import bz2
import csv
import io
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.time import Time
from gemini_fetch import cube
from retrieve import raw
from scipy.fft import fft2
from scipy.signal.windows import tukey

HERE = Path(__file__).resolve().parent


def reduce_one(row):
    cube(row)
    p = raw / row["file"]
    data, h = fits.getdata(
        io.BytesIO(bz2.decompress(p.read_bytes())), header=True, memmap=False
    )
    assert data.shape == (1000, 256, 256) and h["INSTRUME"] == "Alopeke"
    assert h["OBJECT"] == row["object"]
    assert abs(h["MJD-OBS"] - Time(row["ut"]).mjd) * 86400 < 1
    assert h["DATE-OBS"].replace("-", "") == p.name[1:9]
    assert abs(h["EXPTIME"] - 0.06) < 0.0001
    arm = p.name[14]
    assert h["FILTER"] == "clear" or h["FILTER"].lower()[0] == arm
    window = tukey(256, 0.20).astype("f")
    ap = window[:, None] * window
    split = np.zeros((2, 256, 256))
    for block in np.array_split(data, 20):
        a = block.astype("f")
        sky = np.median(a[:, ::8, ::8], axis=(1, 2))
        power = abs(fft2((a - sky[:, None, None]) * ap)) ** 2
        split += power.reshape(-1, 2, 256, 256).sum(axis=0, dtype=float)
    np.savez(p.with_suffix(".npz"), split=split / 500, ps=split.sum(axis=0) / 1000)
    print(p.name, flush=True)
    return {
        "file": p.name,
        "star": h["OBJECT"],
        "night": h["DATE-OBS"],
        "arm": arm,
        "band": h["FILTER"],
        "seq": int(p.name[10:14]),
        "mjd": h["MJD-OBS"],
        "seconds": h["EXPTIME"],
        "frames": len(data),
        "peak": int(data.max()),
        "at_ceiling": int((data >= 65535).sum()),
    }


def run():
    raw.mkdir(exist_ok=True)
    with (HERE / "gem49.tsv").open() as f, ProcessPoolExecutor(3) as pool:
        table = pd.DataFrame(pool.map(reduce_one, csv.DictReader(f, delimiter="\t")))
    table.to_csv("gem49_epochs.csv", index=False)


if __name__ == "__main__":
    run()
