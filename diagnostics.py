"""Keep extreme negative samples for an explicit eclipse and artifact check."""

from pathlib import Path

import numpy as np
import pandas as pd

from inspect_lc import load, phase
from vet import measure, windows

rows = []
for file in sorted(Path("data/lc").glob("*.fits")):
    tic, sector = map(int, file.stem.split("-"))
    t, y, h = load(tic, sector, window=1.5)
    raw = pd.Series(y, index=pd.to_timedelta(t, unit="D"))
    smooth = raw.rolling("40min", center=True, min_periods=15).median().to_numpy()
    i = np.nanargmin(smooth)
    rows.append(
        [tic, sector, t[i], -smooth[i], h["TESSMAG"], h["RA_OBJ"], h["DEC_OBJ"]]
    )
df = pd.DataFrame(rows, columns="tic sector btjd deepest_40min_ppm Tmag RA DEC".split())
df.to_csv("results/unclipped.csv", index=False)
print(len(df), df.tic.nunique())
print(df[df.tic.isin([437259912, 293563017])].to_string(index=False))
t = pd.read_csv("results/events.csv")
f = np.load("results/437259912_fit.npz")
p, e, h = [float(f[k]) for k in "peh"]
match = t[(abs(t.period - p) < 0.001) & (abs(phase(t.time0bt, p, e)) < 0.1)]
print("period/epoch matches", match.ticid.unique())
print("radius proxy", 109.1 * 0.379101 * np.sqrt(float(f["d"]) * 1e-6))
for row in pd.read_csv("results/437259912_bls.csv").head(6).itertuples():
    obs = windows(tic=437259912, sectors=[9, 63, 90])
    print(row.period, measure(obs, row.period, row.epoch, row.hours))
