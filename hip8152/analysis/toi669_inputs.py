"""Anonymous products for the fixed TOI-669 follow-up."""

import csv
import hashlib
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from retrieve import raw, retrieve
from spacecraft_fetch import get
from survey_inputs import VIZ, load

TIC = 124573851
P = 9.52923222053
E = 1550.98744908
CLOCK = {"b": (3.945152, 1546.1419, 2.6), "c": (P, E, 2.88914)}
SECTORS = (9, 35, 62, 89)


def shape(t, clock, ingress=0.16):
    period, epoch, h = clock
    dt = np.abs(((t - epoch + period / 2) % period - period / 2) * 24)
    return np.clip((0.5 * h - dt) / (ingress * h), 0, 1)


def check(row):
    retrieve(row)
    if hashlib.sha256((raw / row["file"]).read_bytes()).hexdigest() != row["sha256"]:
        raise ValueError(row["file"])


def fetch():
    load()
    with open("toi669.tsv") as f, ThreadPoolExecutor(3) as pool:
        list(pool.map(check, csv.DictReader(f, delimiter="\t")))
    common = {"-c": "158.90066 -5.18168", "-c.rs": 180, "-out.max": 1000}
    get(
        {
            "cat669": (
                VIZ,
                {
                    "-source": "I/355/gaiadr3",
                    **common,
                    "-out": "Source,RA_ICRS,DE_ICRS,pmRA,pmDE,Plx,Gmag,BPmag,RPmag,RUWE",
                },
            ),
            "t659": (
                VIZ,
                {
                    "-source": "IV/39/tic82",
                    **common,
                    "-out": "TIC,RAJ2000,DEJ2000,Tmag,GAIA",
                },
            ),
        }
    )


if __name__ == "__main__":
    fetch()
