"""Check Hipparcos/Gaia proper motion and Gaia DR4 non-single-star catalogs."""

from concurrent.futures import ThreadPoolExecutor
from io import BytesIO
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy.stats import chi2

ID = 5140454049422547200
TABLES = [
    "nss_acceleration_astro",
    "nss_multiple_orbits",
    "nss_multiplicity",
    "nss_non_linear_spectro",
    "nss_resolved_pair",
    "nss_two_body_orbit",
    "nss_vim_fl",
    "vari_eclipsing_binary",
]


def get(name, url, params):
    folder = Path("raw/companions")
    folder.mkdir(exist_ok=True, parents=True)
    path = folder / name
    if not path.exists():
        r = requests.get(url, params=params, auth=lambda req: req, timeout=100)
        r.raise_for_status()
        if r.content.lstrip().startswith(b"<") or b"#INFO\tError=" in r.content:
            raise ValueError(name)
        path.write_bytes(r.content)
    return path.read_bytes()


def gaia(table):
    field = "source_id"
    if table == "nss_resolved_pair":
        field += " OR source_id_secondary"  # either component
    condition = " or ".join(f"{key}={ID}" for key in field.split(" OR "))
    query = f"select top 10 * from gaiadr4.{table} where {condition}"
    b = get(
        table,
        "https://gea.esac.esa.int/tap-server/tap/sync",
        {"request": "doQuery", "lang": "ADQL", "format": "csv", "query": query},
    )
    df = pd.read_csv(BytesIO(b))
    assert "source_id" in df and len(df) < 10
    return df


def catalog(source):
    b = get(
        source.replace("/", "_"),
        "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
        {"-source": source, "HIP": 8152, "-out.all": 1, "-out.max": 10},
    )
    lines = b.decode().splitlines()
    j = next(i for i, s in enumerate(lines) if s.startswith("recno\t"))
    row = dict(zip(lines[j].split("\t"), lines[j + 3].split("\t")))
    assert int(row["HIP"]) == 8152 and int(row.get("Gaia", row.get("GaiaEDR3"))) == ID
    return row


def run():
    g = gaia("gaia_source")
    assert len(g) == 1 and int(g.source_id.iloc[0]) == ID
    h = catalog("J/ApJS/254/42/catalog")
    k = catalog("J/A+A/657/A7/tablea1")
    value = float(h["chi2"])
    values = {
        "HGCA_chi2": value,
        "HGCA_tail_2df": chi2.sf(value, 2),
        "Kervella_anomaly_snr": float(k["snrPMaH2EG3b"]),
        "DR4_ruwe": g.ruwe.iloc[0],
        "DR4_multi_peak_pct": g.ipd_frac_multi_peak.iloc[0],
    }
    with ThreadPoolExecutor(3) as pool:
        for name, table in zip(TABLES, pool.map(gaia, TABLES)):
            values[name + "_rows"] = len(table)
    df = pd.DataFrame(values.items(), columns=["metric", "value"])
    print(df.to_string(index=False))
    assert np.isfinite(df.value).all()
    df.to_csv("companion_catalogs.csv", index=False, float_format="%.8g")


if __name__ == "__main__":
    run()
