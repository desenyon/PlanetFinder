"""Check wide-field catalog searches without conflating coverage and catalog entries."""

import hashlib
import re
import zipfile

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from independent_flux import raw
from widefield_fetch import CATALOGS, TARGET


def vespa():
    p = raw / "vespa.zip"
    assert (
        hashlib.sha256(p.read_bytes()).hexdigest()
        == "6c5d162155e4bc8fee70743acb759572d2e0bd6eb6331a46a4553122d8b69767"
    )
    with zipfile.ZipFile(p) as z:
        d = pd.read_csv(z.open("export.csv"), usecols=["SuperWASP ID", "RA", "Dec"])
    assert len(d) == 255615
    # No point outside this hour of RA can be the closest. The whole cone
    # is at 01:44:50 and far from the poles.
    b = d.drop_duplicates("SuperWASP ID")
    pos = b[b.RA.str.match("^0?1h")]
    x = SkyCoord(pos.RA.tolist(), pos.Dec.tolist(), unit=("hourangle", "deg"))
    sep = x.separation(SkyCoord(*TARGET, unit="deg")).arcsec
    assert min(sep) < 3600
    return len(b), np.min(sep)


def records(k):
    s = (raw / k).read_text()
    assert "#Column" in s and "#Name:" in s and "Error=" not in s
    return [line.split("\t") for line in s.splitlines() if re.match(r"^\s*\d", line)]


def checks():
    rows = []
    for survey, prefix in [("NASA KELT", "k"), ("NASA SuperWASP", "w")]:
        a, b, c = [pd.read_csv(raw / (prefix + f)) for f in "hwc"]
        assert a.empty and b.empty and len(c) > 0
        assert "ra" in a and "dec" in b and "npts" in c
        rows.append(
            {
                "source": survey,
                "radius_arcsec": 72,
                "geometry": "box half-width",
                "matches": 0,
                "control": len(c),
            }
        )
    for k in ["wasphip", "waspwide"]:
        assert (
            "No objects matching specified criteria were found" in (raw / k).read_text()
        )
    count = (raw / "waspctl").read_text().count("/csv?object=")
    assert count > 0
    rows.append(
        {
            "source": "CERIT WASP",
            "radius_arcsec": 72,
            "geometry": "cone",
            "matches": 0,
            "control": count,
        }
    )
    for k, code in CATALOGS.items():
        assert not records(k) and "#Column\t_r" in (raw / k).read_text(), code
        control = np.nan
        if k in ["v6", "v7", "v8", "vasas"]:
            control = len(records("wide" + k[1:]))
            assert control > 0
        rows.append(
            {
                "source": code,
                "radius_arcsec": 180,
                "geometry": "cone",
                "matches": 0,
                "control": control,
            }
        )
    ev = records("evryt")
    assert len(ev) == 43 and 266 not in [int(float(r[0])) for r in ev]
    assert len(records("ticwide")) == 3 and len(records("gaiawide")) == 3
    n, dist = vespa()
    rows.append(
        {
            "source": "VeSPA 6",
            "radius_arcsec": 180,
            "geometry": "cone",
            "matches": int(dist < 180),
            "catalog_stars": n,
            "nearest_arcsec": dist,
        }
    )
    return pd.DataFrame(rows)


if __name__ == "__main__":
    d = checks()
    d.to_csv("widefield.csv", index=False, float_format="%.9g")
    print(d.to_string(index=False))
