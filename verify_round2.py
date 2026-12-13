"""Independent snapshot checks for the second search, including the S100 quality cut."""

from pathlib import Path

import pandas as pd
from astropy.io import fits

from alternate_check import ephemeris
from expand import R
from validation import summary


def read(stem):
    return pd.read_csv(R / f"{stem}.csv")


targets = read("targets")
assert len(targets) == targets.ticid.nunique() == 131
assert not set(targets.ticid).intersection(read("original").tic)
assert set(targets.ticid) - set(read("checks").tic) == {95212566, 431810418}
assert len(list(Path("data/lc").glob("*.fits"))) == 1038
assert len((R / "products.txt").read_text().splitlines()) == 792
p, e, h = ephemeris()
with fits.open(next(Path("data/alternate").glob("*qlp*s0100*.fits"))) as hd:
    a = hd[1].data
    for n in [219, 220, 221]:
        m = abs(a["TIME"] - e - n * p) * 24 < h / 2
        assert m.sum() > 0 and bool((a["QUALITY"][m] == 0).any()) == (n == 219)
for tic, n in [(437259912, 7), (306990399, 17), (317597583, 53), (298070500, 10)]:
    raw = read(f"{tic}_timing")
    rows = raw[raw.source.isin(["original", "outside", "QLP extra"])]
    assert len(rows) == rows.cycle.nunique() == n
    if tic == 306990399:
        assert (rows.ppm > 0).all() and (rows.sector >= 100).sum() == 8
    controls = read(f"{tic}_controls")
    assert (
        len(controls) == 181
        and controls.ratio.iloc[0] > 10
        and controls.ratio.iloc[1:].abs().max() < 3.5
    )
    forecast = read(f"{tic}_predictions")
    assert forecast.mid_utc.is_monotonic_increasing
assert (
    len(read("residual")) == 914
    and len(read("retest")) == 451
    and len(read("repeat")) == 8
)
a = read("164767175_repeat")
assert len(a) == 21 and (a[a.sector >= 107].ppm > 0).sum() == 6
assert abs(summary(a[a.sector == 108].values)[0] - 216.28) < 0.1
assert len(read("306990399_repeat")) == 41
for tic in [164767175, 306990399]:
    x = read("confirm").query("tic==@tic")
    assert len(x) == 4 and (x.omit_min > 0).all()
    assert read(f"{tic}_repeat_controls").ratio.iloc[1:].abs().max() < 4
assert len(read("centers")) == 4 and len(read("repeat_centers")) == 2
manifest = (R / "inputs.sha256").read_text().splitlines()
assert len(manifest) == 1430 and all(
    Path(line.split("  ", 1)[1]).is_file() for line in manifest
)
print(
    "Round 2 sample, quality flags, distinct windows, phase controls, residuals, sectors and input inventory passed."
)
noise = read("noise")
clean = noise[
    (noise.search == "fits") | noise.tic.isin([306990399, 286763141, 164767175])
]
assert len(clean) == 7 and clean.deeper.eq(0).all() and clean.brighter.eq(0).all()
assert clean.noise_sd.max() < 1.3
print("Seven leading signals passed the saved random phase checks.")
