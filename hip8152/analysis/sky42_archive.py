"""Check the ESO search by sky position, independent of target naming."""

import numpy as np
import pandas as pd
from astropy.utils import iers
from extra669_ir import btjd
from retrieve import raw
from spacecraft_fetch import ESO, get, tap
from toi669_inputs import CLOCK
from toi707_events import dt


def run():
    iers.conf.auto_download = False
    q = {}
    for key, ra, dec in [
        ("TOI669", 158.90066, -5.18168),
        ("TOI707", 98.729583, -67.537275),
        ("HIP", 26.2093, -18.4014),
    ]:
        query = f"select top 2000 obs_publisher_did,obs_id,obs_collection,dataproduct_type,target_name,s_ra,s_dec,instrument_name,t_min,t_max,t_exptime,snr,access_estsize from ivoa.obscore where s_ra between {ra - 0.035} and {ra + 0.035} and s_dec between {dec - 0.035} and {dec + 0.035}"
        q["obs" + key] = tap(ESO, query)
    raw.mkdir(exist_ok=True)
    get(q)
    records = []
    for key in sorted(q):
        d = pd.read_csv(raw / key)
        assert len(d) < 2000
        for (instrument, kind), part in d[
            d.dataproduct_type.isin(["spectrum", "image"])
        ].groupby(["instrument_name", "dataproduct_type"]):
            row = {
                "target": key[3:],
                "instrument": instrument,
                "kind": kind,
                "products": part.obs_publisher_did.nunique(),
                "starts": part.t_min.nunique(),
                "observations": part.obs_id.nunique(),
                "first_mjd": part.t_min.min(),
                "last_mjd": part.t_max.max(),
            }
            if instrument == "VIRCAM":
                assert key == "obsTOI669"
                t = btjd((part.t_min + part.t_max) / 2)
                h = dt(t, CLOCK["c"])
                row.update(
                    nearest_h=np.min(abs(h)), inside=sum(abs(h) < CLOCK["c"][2] / 2)
                )
            records.append(row)
    return pd.DataFrame(records)


if __name__ == "__main__":
    tab = run()
    tab.to_csv("sky42_archive.csv", index=False, float_format="%.12g")
    print(tab.round(3).to_string(index=False))
