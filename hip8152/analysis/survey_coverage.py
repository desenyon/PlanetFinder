"""Recheck additional independent public archives for HIP 8152. Run in analysis/."""

import hashlib
import io

import numpy as np
import pandas as pd
import requests
from astropy.table import Table
from independent_flux import E, H, P, btjd, phase, raw

CADC = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync"
EU = "https://eas.esac.esa.int/tap-server/tap/sync"
HEA = "https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync"
FIELD = "FROM caom2.Observation AS o JOIN caom2.Plane AS p ON o.obsID=p.obsID WHERE CONTAINS(POINT('ICRS',26.2092,-18.40145),p.position_bounds)=1"
QUERIES = {
    "cadc_other": (
        CADC,
        "SELECT TOP 5000 collection,observationID,instrument_name,time_bounds_lower,time_bounds_upper "
        + FIELD
        + " AND collection <> 'TESS'",
    ),
    "cadc_count": (
        CADC,
        "SELECT collection,count(*) as n " + FIELD + " GROUP BY collection",
    ),
    "euobs": (
        EU,
        "select top 100 obs_id,t_min,t_max,instrument_name from ivoa.obscore where 1=contains(point('ICRS',26.2092,-18.40145),s_region)",
    ),
    "euframes": (
        EU,
        "select top 100 calibrated_frame_oid,ra,dec from dr1.calibrated_frame where 1=contains(point('ICRS',ra,dec),circle('ICRS',26.2092,-18.40145,1.0))",
    ),
    "euwide": (
        EU,
        "select top 50 object_id,right_ascension,declination from dr1.mer_catalogue_wide_survey where 1=contains(point('ICRS',right_ascension,declination),circle('ICRS',26.2092,-18.40145,0.05))",
    ),
}
for k, z in [
    ("swiftmastr", 0.2),
    ("galexlog", 0.65),
    ("xmmmaster", 0.3),
    ("swuvotssob", 0.22),
    ("xmmomsuob", 0.22),
    ("xmmomsuss", 0.006),
    ("swuvotssc", 0.006),
    ("galextdsc", 0.006),
]:
    name = "swiftv" if k == "swiftmastr" else k
    limit = 500 if k == "swiftmastr" else 100
    QUERIES[name] = (
        HEA,
        f"select top {limit} * from {k} where 1=contains(point('ICRS',ra,dec),circle('ICRS',26.2092,-18.40145,{z}))",
    )


def read(k, refresh=False):
    url, q = QUERIES[k]
    file = raw / k
    live = not file.exists() or refresh
    if live:
        params = {"REQUEST": "doQuery", "LANG": "ADQL", "QUERY": q}
        if url != HEA:
            params["FORMAT"] = "csv"
        r = requests.get(url, params=params, auth=lambda r: r, timeout=150)
        r.raise_for_status()
        content = r.content
    else:
        content = file.read_bytes()
    if url == HEA:
        assert b'QUERY_STATUS" value="OK"' in content and b"OVERFLOW" not in content
        d = Table.read(io.BytesIO(content), format="votable").to_pandas()
    else:
        assert not content.lstrip().startswith(b"<")
        d = pd.read_csv(io.BytesIO(content))
    if live:
        file.write_bytes(content)
    return d


def survey(refresh=False):
    raw.mkdir(exist_ok=True)
    data = {k: read(k, refresh) for k in QUERIES}
    counts = data["cadc_count"].set_index("collection").n.drop("TESS")
    c = data["cadc_other"]
    assert (
        len(c) < 5000 and c.groupby("collection").size().to_dict() == counts.to_dict()
    )
    rows = []
    for (archive, inst), d in c.groupby(
        ["collection", "instrument_name"], dropna=False
    ):
        times = d.dropna(subset=["time_bounds_lower", "time_bounds_upper"])
        bounds = times.drop_duplicates(["time_bounds_lower", "time_bounds_upper"])
        mid = (bounds.time_bounds_lower + bounds.time_bounds_upper) / 2
        hours = phase(btjd(mid, "MJD"), P, E) if len(mid) else np.array([])
        selected = bounds[abs(hours) < H / 2]
        ids = sorted(d.observationID.astype(str))
        rows.append(
            {
                "collection": archive,
                "instrument": inst,
                "planes": len(d),
                "distinct_bounds": len(mid),
                "in_window": len(selected),
                "nearest_hours": np.min(abs(hours)) if len(mid) else np.nan,
                "id_hash": hashlib.sha256("\n".join(ids).encode()).hexdigest(),
            }
        )
        if len(selected):
            print(selected[["collection", "observationID", "time_bounds_lower"]])
    g = data["galexlog"]
    assert (
        len(g) == 2
        and (
            g[
                [
                    "number_nuv_visits",
                    "number_fuv_visits",
                    "nuv_exposure",
                    "fuv_exposure",
                ]
            ]
            == 0
        )
        .all()
        .all()
    )
    for k, q in data.items():
        if k not in ["cadc_count", "cadc_other", "galexlog"]:
            assert len(q) == 0, k
    return pd.DataFrame(rows)


if __name__ == "__main__":
    import sys

    d = survey("--refresh" in sys.argv)
    print(d.iloc[:, :-1].to_string(index=False))
    d.to_csv("survey_coverage.csv", index=False, float_format="%.9g")
