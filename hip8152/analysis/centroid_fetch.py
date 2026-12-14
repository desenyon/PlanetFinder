"""Retrieve Gaia products for the transit-time astrometry and spectral checks."""

import csv
from concurrent.futures import ThreadPoolExecutor

from followup_fetch import gaia_group
from retrieve import raw


def fetch():
    raw.mkdir(exist_ok=True)
    groups = []
    for filename in ["gaia_groups.tsv", "epoch_spectra.tsv"]:
        with open(filename) as stream:
            groups.extend(
                row
                for row in csv.DictReader(stream, delimiter="\t")
                if row["product"] != "ccd"
            )
    with ThreadPoolExecutor(2) as pool:
        list(pool.map(gaia_group, groups))


if __name__ == "__main__":
    fetch()
