"""Anonymous reduced and parent FEROS files and two ESPRESSO templates."""

import csv
import hashlib
from pathlib import Path

import pandas as pd
from retrieve import raw, retrieve

from spacecraft_fetch import ESO, get, tap

IDS = ["ADP.2024-12-05T13:00:33.963", "ADP.2024-12-15T04:05:00.914"]
REFERENCES = ["ADP.2022-12-05T11:56:17.824", "ADP.2022-11-04T11:55:39.922"]
DIGEST = [
    "12d1efbaabd60114a94ae84b5198adcc40560d92f859a7a4b178b49c7d060cd3",
    "ac458a40031f91e74a7c6cb24db7365ffa9240b7afe15bb053dc9d205c44a39a",
]

ANCILLARY = ["ADP.2024-12-05T13:00:33.964", "ADP.2024-12-15T04:05:00.915"]
ARCHIVE_SHA = [
    "0ff6e12184127aee060a251f42fa0efbd79e87ebbf6ae25a6116c8a07f7ccdb6",
    "7668058cfcd14b6e44362943164024821dbea90eb91de2f39271fb22a65aef6b",
]


def download():
    raw.mkdir(exist_ok=True)
    get(
        {
            "spec_meta": tap(
                ESO,
                "select top 10 * from ivoa.obscore where instrument_name='FEROS' and s_ra between 26.16 and 26.23 and s_dec between -18.43 and -18.37",
            )
        }
    )
    assert sorted(pd.read_csv(raw / "spec_meta").dp_id) == IDS
    with open("followup.tsv") as f:
        parents = [
            r
            for r in csv.DictReader(f, delimiter="\t")
            if r["file"].startswith("FEROS.")
        ]
    assert len(parents) == 2
    for r in parents:
        retrieve(r)
        assert hashlib.sha256((raw / r["file"]).read_bytes()).hexdigest() == r["sha256"]
    checks = {
        p: v
        for v, p in (
            line.split() for line in Path("spectra.sha256").read_text().splitlines()
        )
    }
    files = {f + ".fits": v for f, v in zip(IDS, DIGEST)}
    for f in REFERENCES:
        filename = f + ".s1d.fits"
        files[filename] = checks[str(raw / filename)]
    get(
        {
            f: (
                "https://dataportal.eso.org/dataPortal/file/"
                + f.split(".s1d")[0].removesuffix(".fits"),
                {},
            )
            for f in files
        }
    )
    get(
        {
            f + ".links": (
                "https://archive.eso.org/datalink/links",
                {"ID": "ivo://eso.org/ID?" + f},
            )
            for f in IDS
        }
    )
    for f, k in zip(IDS, ANCILLARY):
        assert "dataPortal/file/" + k in (raw / (f + ".links")).read_text()
    get(
        {
            k + ".tgz": ("https://dataportal.eso.org/dataPortal/file/" + k, {})
            for k in ANCILLARY
        }
    )
    files.update({k + ".tgz": v for k, v in zip(ANCILLARY, ARCHIVE_SHA)})
    for f, v in files.items():
        assert hashlib.sha256((raw / f).read_bytes()).hexdigest() == v, f


if __name__ == "__main__":
    download()
