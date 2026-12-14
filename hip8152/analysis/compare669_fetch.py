"""Isolate simultaneous TOI-669 Gaia G-band crossings from one verified archive partition."""

import csv
from pathlib import Path

import numpy as np
import pandas as pd
from followup_fetch import read_group
from gaia669_fetch import HOST
from gaia_field_fetch import COLUMNS
from toi669_inputs import raw

FILE = raw / "field669.parquet"


def fetch():
    raw.mkdir(exist_ok=True)
    if FILE.exists():
        return
    with Path(__file__).resolve().with_name("toi669_gaia.tsv").open() as f:
        row = next(
            r for r in csv.DictReader(f, delimiter="\t") if r["product"] == "phot"
        )
    d = read_group(row, COLUMNS).to_pandas()
    ids = d.transit_id.to_numpy()
    d["obmt"] = (ids >> 17) * 0.0002048
    d["fov"] = 1 + ((ids >> 15) & 3)
    d["row"] = (ids >> 12) & 7
    valid = (
        np.isfinite(d.g_flux + d.g_flux_error + d.g_obs_time)
        & (d.g_flux > 0)
        & (d.g_flux_error > 0)
        & (d.g_n_obs >= 5)
    )
    d = d[valid].copy()
    v = d[d.source_id == HOST].sort_values("obmt")
    v = v[np.r_[True, np.diff(v.obmt) > 5]]
    assert len(v) == 59
    sec = v.obmt.to_numpy()
    i = np.searchsorted((sec[:-1] + sec[1:]) / 2, d.obmt)
    d["visit"] = i
    d["rel_sec"] = d.obmt - sec[i]
    d = d[(abs(d.rel_sec) <= 120) & (d.fov == v.fov.to_numpy()[i])].copy()
    assert d.row.between(1, 7).all() and d.fov.between(1, 2).all()
    d.to_parquet(FILE, index=False)


if __name__ == "__main__":
    fetch()
    d = pd.read_parquet(FILE)
    print(len(d), d.source_id.nunique(), d[d.source_id == HOST].g_mag.median())
