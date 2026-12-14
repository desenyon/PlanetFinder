"""Fetch the three Gaia row groups and only the required ground-based files."""

import csv
from hashlib import sha256

from followup_fetch import gaia_group
from retrieve import raw, retrieve


def get():
    raw.mkdir(exist_ok=True)
    with open("scan_groups.tsv") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            gaia_group(row)
    files = {
        "61272.dat",
        "61273.extra",
        "61252.fits",
        "61253.fits",
        "6124.fits",
        "79274.fits",
        "79275.dat",
    }
    for manifest in ["sources.tsv", "followup.tsv", "scan_sources.tsv"]:
        with open(manifest) as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                if row["file"] in files:
                    retrieve(row)
                    if (
                        sha256((raw / row["file"]).read_bytes()).hexdigest()
                        != row["sha256"]
                    ):
                        raise ValueError(row["file"])
                    files.remove(row["file"])
    assert not files


if __name__ == "__main__":
    get()
