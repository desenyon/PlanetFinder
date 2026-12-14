"""Get a checksum-verified Gaia DR4 field and retain matched measurements locally."""

import csv

import numpy as np
from followup_fetch import gaia_group, read_group
from independent_flux import raw

HOST = 5140454049422547200
STARS = {
    HOST: 164767175,
    5140453907687909504: 164767177,
    5140453838968427648: 632497894,
    5140453911983593984: 164767176,
}
COLUMNS = [
    "source_id",
    "transit_id",
    "g_obs_time",
    "g_n_obs",
    "g_flux",
    "g_flux_error",
    "g_mag",
    "transit_acq_flags",
]
FILE = raw / "g4_crossings.parquet"


def match(a):
    # Gaia DR4 transit identifier. Match using spacecraft time, since
    # barycentric light-time corrections depend on each star's position.
    d = a.to_pandas()
    ids = d.transit_id.to_numpy()
    d["obmt"] = (ids >> 17) * 0.0002048
    d["fov"] = 1 + ((ids >> 15) & 3)
    d["row"] = (ids >> 12) & 7
    ok = (
        np.isfinite(d.g_flux + d.g_flux_error + d.g_obs_time)
        & (d.g_flux_error > 0)
        & (d.g_flux > 0)
        & (d.g_n_obs >= 5)
    )
    d = d[ok].copy()
    v = d[d.source_id == HOST].sort_values("obmt")
    v = v[np.r_[True, np.diff(v.obmt) > 5]]
    assert len(v) == 63 and min(np.diff(v.obmt)) > 240
    sec = v.obmt.to_numpy()
    i = np.searchsorted((sec[:-1] + sec[1:]) / 2, d.obmt)
    d["visit"] = i
    d["rel_sec"] = d.obmt - sec[i]
    d = d[(abs(d.rel_sec) <= 120) & (d.fov == v.fov.to_numpy()[i])].copy()
    assert d["row"].between(1, 7).all() and d.fov.between(1, 2).all()
    d.to_parquet(FILE, index=False)


def fetch():
    raw.mkdir(exist_ok=True)
    with open("gaia_groups.tsv") as f:
        records = {r["product"]: r for r in csv.DictReader(f, delimiter="\t")}
    if not FILE.exists():
        match(read_group(records["phot"], COLUMNS))
    gaia_group(records["ast"])


if __name__ == "__main__":
    fetch()
