from pathlib import Path

import requests

for star, x, y in [
    (293563017, 28.50725, 3.93801),
    (437259912, 170.193923, -19.652016),
    (322705950, 279.19188, 25.39887),
    (61710094, 335.4723, -31.52293),
]:
    q = f"""SELECT source_id,ra,dec,phot_g_mean_mag,phot_rp_mean_mag,parallax,pmra,pmdec,ruwe,non_single_star,phot_variable_flag FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{x},{y},0.025)) ORDER BY phot_g_mean_mag"""
    r = requests.get(
        "https://gea.esac.esa.int/tap-server/tap/sync",
        params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q},
        timeout=60,
    )
    print(r.status_code, r.text[:850])
    r.raise_for_status()
    Path(f"data/{star}-gaia.csv").write_bytes(r.content)
