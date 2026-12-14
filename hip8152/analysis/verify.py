"""Offline numerical consistency tests after reproduction."""

import numpy as np
import pandas as pd
from join import esps
from rv import table
from phot import events
from cheops import visits
from ground import phase, hip
from pathlib import Path

a = esps()
assert len(a) == 26 and a.qc.eq(1).all()
assert len(table()) == 94
rv = pd.read_csv("rv_summary.csv", index_col=0)
assert rv.loc["combined", "n"] == 120
np.testing.assert_allclose(
    rv.loc["combined", ["K", "formal"]].values.astype(float), [0.803, 0.322], atol=0.003
)
d = pd.read_csv("photometry.csv")
x = d.query("key=='hip' and test=='all'").iloc[0]
assert x.n == events("hip", "short").n.nunique() == 20
np.testing.assert_allclose([x.depth, x.error], [187.1, 28.3], atol=0.2)
sh = pd.read_csv("trials.csv")
assert sh[["FPP", "NFPP"]].notna().all().all()
assert (sh.FPP + 1e-10 >= sh.NFPP).all()
t = sh[sh.key == "hip"]
for model in ("main", "hobson", "wiyn", "palomar", "no3", "red", "sap", "weak", "tic"):
    sub = t[t.variant == model]
    assert len(sub) >= 3 and sub.FPP.mean() < 0.015 and sub.NFPP.mean() < 0.001
assert len(t[(t.variant == "main") & (t.N == 500000)]) == 10
assert t[t.variant == "none"].FPP.mean() > 0.015
u = visits().drop_duplicates("bjd_start")
p, e, h = hip["short"]
assert len(u) == 5
mid = (u.bjd_start + u.bjd_end) / 2 - 2457000
assert (abs(phase(mid, p, e)) > (u.bjd_end - u.bjd_start) * 12 + h / 2).all()
r = pd.read_csv("robust.csv")
assert len(r) == 39
print(
    "Verified public data counts, transit, velocity, alternative models and CHEOPS coverage."
)
from astropy.coordinates import SkyCoord

gaia = pd.read_csv("raw/hipg4.csv")
coords = SkyCoord(gaia.ra, gaia.dec, unit="deg")
host = gaia.phot_g_mean_mag.argmin()
nearest = np.sort(coords[host].separation(coords).arcsec)[1]
np.testing.assert_allclose(nearest, 67.31, atol=0.1)
activity = pd.read_csv("activity.csv")
assert len(activity) == 16
np.testing.assert_allclose(activity.iloc[:3].K, [0.803, 0.855, 0.908], atol=0.005)
assert (activity.K > 0).all()
assert len(sh) == 74
print("Verified Gaia separation and velocity sensitivity tests.")
