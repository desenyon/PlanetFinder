"""Updated published transit ephemerides for contamination checks."""

import pandas as pd
import requests

from gather3 import D

if __name__ == "__main__":
    q = "select pl_name,tic_id,pl_orbper,pl_tranmid,pl_trandur,pl_trandep,pl_rade,ra,dec from ps where default_flag=1 and tran_flag=1 and tic_id is not null"
    u = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
    r = requests.get(u, params={"query": q, "format": "csv"}, timeout=80)
    r.raise_for_status()
    assert "pl_orbper" in r.text
    p = D / "transits.csv"
    p.write_bytes(r.content)
    print(pd.read_csv(p).shape)
