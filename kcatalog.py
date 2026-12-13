"""Retrieve the Kepler survey catalogs for targeting and exclusion checks."""

from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import requests

D = Path("data/k4")
R = Path("results/k4")
D.mkdir(parents=True, exist_ok=True)
R.mkdir(parents=True, exist_ok=True)
SQL = {
    "koi": "select kepid,kepoi_name,kepler_name,koi_disposition,koi_pdisposition,koi_period,koi_time0bk,koi_duration,koi_depth,koi_prad,koi_model_snr,koi_srad,koi_smass,koi_steff,koi_kepmag,ra,dec from cumulative",
    "dr25": "select kepid,tce_plnt_num,tce_period,tce_time0bk,tce_duration,tce_depth,tce_prad,tce_model_snr from q1_q17_dr25_tce",
    "dr24": "select kepid,tce_period,tce_time0bk,tce_duration from q1_q17_dr24_tce",
    "ps": "select pl_name,hostname,pl_orbper,pl_tranmid,pl_trandur,pl_rade,st_rad,st_mass,ra,dec from ps where default_flag=1 and hostname like 'Kepler-%'",
    "schema": "select table_name,column_name from TAP_SCHEMA.columns where table_name in ('ps','q1_q17_dr25_tce','cumulative')",
}


def get(key):
    path = D / f"{key}.csv"
    if path.exists():
        return
    r = requests.get(
        "https://exoplanetarchive.ipac.caltech.edu/TAP/sync",
        params={"query": SQL[key], "format": "csv"},
        timeout=120,
    )
    print(key, r.status_code, len(r.content), r.text[:190], flush=True)
    if r.ok and len(r.content) > 5000 and not r.text.startswith("<"):
        path.write_bytes(r.content)


if __name__ == "__main__":
    if not (D / "rowe.csv").exists():
        response = requests.get(
            "https://kona.ubishops.ca/architecture/KeplerARCH_20231117.csv", timeout=90
        )
        response.raise_for_status()
        assert response.text.startswith("KIC,KOI,Kepler-ID,")
        (D / "rowe.csv").write_bytes(response.content)
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(get, SQL))
