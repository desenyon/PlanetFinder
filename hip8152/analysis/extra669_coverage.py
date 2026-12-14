"""Cross-check SPHEREx sampling, public photometry lookups and early velocities."""

import hashlib
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
import requests
from extra669_ir import CLOCK, btjd
from independent_flux import E, H, P, raw
from independent_flux import btjd as hip_time
from spherex_fetch import IRSA, QUERIES
from widefield_fetch import CATALOGS, NASA, WASP, viz
from widefield_fetch import queries as original

POSITION = "158.90066 -5.18168"
VIZ = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"


def queries():
    q = {}
    for k, position in [("hip", "26.2092 -18.40145"), ("toi", POSITION)]:
        for suffix, sql in QUERIES.items():
            q[k + suffix] = (
                IRSA + "TAP/sync",
                {
                    "request": "doQuery",
                    "lang": "ADQL",
                    "format": "csv",
                    "query": sql.replace(
                        "26.2092,-18.40145", position.replace(" ", ",")
                    ),
                },
            )
        q["ztf" if k == "toi" else "ztfhip"] = (
            "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves",
            {"POS": "CIRCLE " + position + " 0.001", "FORMAT": "csv"},
        )
    for k in ["V/164", "III/283/ravedr6"]:
        q["toiviz" + k.replace("/", "")] = (
            VIZ,
            {"-source": k, "-c": POSITION, "-c.rs": 20, "-out.all": 1, "-out.max": 200},
        )
    for name, c in CATALOGS.items():
        u, p = viz(c, 180, 350)
        q["t669_" + name] = (u, {**p, "-c": POSITION})
    for name in ["kc", "wc", "waspctl"]:
        q["t669_" + name] = original()[name]
    q["t669_wasphip"] = (
        WASP,
        {
            "ra": 158.90066,
            "dec": -5.18168,
            "radius": 0.02,
            "radiusUnit": "deg",
            "limit": 50,
            "ptsmin": 1,
        },
    )
    for k, survey in [("k", "kelt"), ("w", "superwasp")]:
        q["t669_" + k + "h"] = (
            NASA,
            {
                "request": "doQuery",
                "lang": "ADQL",
                "format": "csv",
                "query": f"select top 100 * from {survey}timeseries where ra between 158.88066 and 158.92066 and dec between -5.20168 and -5.16168",
            },
        )
    return q


def fetch(entry):
    name, (url, p) = entry
    path = raw / name
    if path.exists():
        return
    r = requests.get(url, params=p, auth=lambda req: req, timeout=100)
    r.raise_for_status()
    if not r.content or b"#INFO\tError=" in r.content:
        raise ValueError(name)
    path.write_bytes(r.content)


def coverage():
    result = []
    for name in ["hip", "toi"]:
        a, b = [pd.read_csv(raw / (name + s)) for s in ("splist2", "spfilters")]
        assert max(len(a), len(b)) < 5000
        d = a.merge(b, on="obs_publisher_did", validate="one_to_one")
        assert len(a) == len(b) == len(d)
        assert not d.duplicated(["obs_id", "energy_bandpassname"]).any()
        digest = hashlib.sha256(
            "\n".join(sorted(d.obs_publisher_did)).encode()
        ).hexdigest()
        np.testing.assert_allclose(d.time_bounds_lower, d.t_min, atol=1.0e-6, rtol=0)
        mid = (d.time_bounds_lower + d.time_bounds_upper).values / 2
        span = (d.time_bounds_upper - d.time_bounds_lower).values * 12
        assert min(span) > 0
        t = btjd(mid) if name == "toi" else hip_time(mid, "MJD")
        for label, (p, e, h) in (CLOCK if name == "toi" else {"d": (P, E, H)}).items():
            dt = np.abs(((t - e + p / 2) % p - p / 2) * 24)
            inside = dt <= h / 2
            overlap = dt <= h / 2 + span
            result.append(
                {
                    "target": name,
                    "label": label,
                    "planes": len(d),
                    "visits": d.obs_id.nunique(),
                    "latest_mjd": max(mid),
                    "nearest_hr": min(dt),
                    "overlap_visits": d[overlap].obs_id.nunique(),
                    "in_visits": d[inside].obs_id.nunique(),
                    "in_planes": sum(inside),
                    "digest": digest,
                }
            )
    return pd.DataFrame(result)


def checks():
    rows = []
    for target, f in [("HIP8152", "ztfhip"), ("TOI669", "ztf")]:
        cat = pd.read_csv(raw / f)
        assert "hjd" in cat
        rows.append(
            {"target": target, "source": "ZTF", "radius_as": 3.6, "rows": len(cat)}
        )
    for name, code in CATALOGS.items():
        content = (raw / ("t669_" + name)).read_text()
        assert "Error=" not in content and "#Name:" in content and "#Column" in content
        count = sum(line.lstrip()[:1].isnumeric() for line in content.splitlines())
        rows.append(
            {"target": "TOI669", "source": code, "radius_as": 180, "rows": count}
        )
    for k, name in [("k", "KELT"), ("w", "SuperWASP")]:
        test, control = [pd.read_csv(raw / ("t669_" + k + t)) for t in ["h", "c"]]
        assert "ra" in test and "npts" in control and len(control) > 0
        rows.append(
            {
                "target": "TOI669",
                "source": name + " box",
                "radius_as": 72,
                "rows": len(test),
                "control": len(control),
            }
        )
    assert (
        "No objects matching specified criteria were found"
        in (raw / "t669_wasphip").read_text()
    )
    n = (raw / "t669_waspctl").read_text().count("/csv?object=")
    assert n > 0
    rows.append(
        {
            "target": "TOI669",
            "source": "CERIT WASP",
            "radius_as": 72,
            "rows": 0,
            "control": n,
        }
    )
    return pd.DataFrame(rows)


def velocities():
    rows = []
    for f, cat in [("toivizV164", "LAMOST DR5"), ("toivizIII283ravedr6", "RAVE DR6")]:
        lines = (raw / f).read_text().splitlines()
        for j, line in enumerate(lines):
            if not line.startswith("_r\t"):
                continue
            keys = line.split("\t")
            if "HRV" not in keys:
                continue
            for s in lines[j + 3 :]:
                if not s.strip() or s.startswith("#"):
                    break
                r = {k: v.strip() for k, v in zip(keys, s.split("\t"))}
                rows.append(
                    {
                        "survey": cat,
                        "obsid": r["ObsID"],
                        "sep_as": float(r["_r"]),
                        "hrv_kms": float(r["HRV"]),
                        "err_kms": float(r["e_HRV"]),
                    }
                )
    a = pd.DataFrame(rows)
    assert a.obsid.is_unique and len(a) == 2
    return a


if __name__ == "__main__":
    raw.mkdir(exist_ok=True)
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(fetch, queries().items()))
    for key, fn in [
        ("sampling", coverage),
        ("surveys", checks),
        ("historical", velocities),
    ]:
        d = fn()
        print(d.to_string(index=False))
        d.to_csv("extra669_" + key + ".csv", index=False, float_format="%.10g")
