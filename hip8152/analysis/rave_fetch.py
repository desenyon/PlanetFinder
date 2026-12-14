"""Public RAVE spectrum, release cross-identifications, field controls and Gaia RVS."""

import csv
import hashlib

from followup_fetch import gaia_group
from spacecraft_fetch import get, raw

OBS = "20070813_0138m19_102"
FIELD = "20070813_0138m19"
VIZ = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"


def fetch():
    raw.mkdir(exist_ok=True)
    q = {
        "cat" + s: (
            VIZ,
            {
                "-source": "III/" + s,
                "-c": "26.2096 -18.4009",
                "-c.rs": 30,
                "-out.all": 1,
                "-out.max": 100,
            },
        )
        for s in ("272", "279", "283", "284", "286")
    }
    q["plate"] = (
        VIZ,
        {"-source": "III/283/ravedr6", "-out.all": 1, "-out.max": 500, "Field": FIELD},
    )
    q["plate2"] = (
        VIZ,
        {
            "-source": "III/283/xgaia2",
            "-out.all": 1,
            "-out.max": 500,
            "ObsID": FIELD + "*",
        },
    )
    q["rvsp"] = VIZ, {"-source": "III/283/spectra", "ObsID": OBS, "-out.all": 1}
    q["rave.fits"] = (
        "https://www.rave-survey.org/files/fits/20070813/RAVE_" + OBS + ".fits",
        {},
    )
    get(q)
    assert (
        hashlib.sha256((raw / "rave.fits").read_bytes()).hexdigest()
        == "ce1cf6c1068c5f4540edd71d8e32e2349872a624c9d33f72fd01f285e3d5aed7"
    )
    for filename in ["gaia_groups.tsv", "epoch_spectra.tsv"]:
        with open(filename) as f:
            for row in csv.DictReader(f, delimiter="\t"):
                if row["product"] in ["rvs", "rv"]:
                    gaia_group(row)


if __name__ == "__main__":
    fetch()
