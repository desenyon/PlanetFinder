"""Check timing, duration, signal stability and noise without tuning on reserve data."""

import numpy as np
import pandas as pd

from assess3 import measure, stat
from hunt3 import R, cats, observations


def analyze(r, stars):
    tic = r.tic
    p, e, h = r.p, r.epoch, r.h
    star = stars.loc[tic]
    mass = star["Stellar Mass (M_Sun)"]
    radius = star["Stellar Radius (R_Sun)"]
    if not mass > 0:
        mass = radius
    circular = (
        24
        * p
        / np.pi
        * np.arcsin(min(1.0, radius / (4.2083 * mass ** (1 / 3) * p ** (2 / 3))))
    )
    sep = min(max(p / q, q / p) for q, _, _ in cats()[tic] if q > 0)
    results = []
    for kw in [{}, {"flux": "SAP_FLUX"}, {"smooth": 9}, {"smooth": 36, "mask": 1.6}]:
        train = observations(tic, **kw)
        test = observations(tic, True, **kw)
        a = measure(train + test, p, e, h)
        b = measure(test, p, e, h)
        d, u = stat(a)
        val, err = stat(b)
        results.extend([d, d / u, val / err])
        if not kw:
            rows = a
            obs = train + test
    loo = [stat(rows[rows[:, 0] != s])[0] for s in np.unique(rows[:, 0])]
    controls = []
    for phase in np.linspace(1.45 * h / 24, p - 1.45 * h / 24, 131):
        d, u = stat(measure(obs, p, e + phase, h))
        controls.append(d / u)
    rms = np.nanstd(controls)
    key = f"{tic}-{p:.6f}"
    pd.DataFrame(rows, columns=["sector", "cycle", "ppm", "error"]).to_csv(
        R / f"events/{key}.csv", index=False
    )
    return [
        tic,
        star.TOI,
        p,
        r.prior,
        h,
        circular,
        sep,
        r.snr,
        r.test_snr,
        *results,
        min(loo),
        max(loo),
        rms,
        np.nanmax(controls),
        np.nanmin(controls),
        results[1] / rms,
    ]


if __name__ == "__main__":
    (R / "events").mkdir(exist_ok=True)
    stars = pd.read_csv(R / "priority.csv").set_index("TIC ID")
    allrows = pd.concat(
        [pd.read_csv(f) for f in sorted(R.glob("held_*.csv"))]
    ).sort_values("test_snr", ascending=False)
    df = allrows.query("test_snr>1.5 and difference>-3.5")
    data = []
    for r in df.itertuples():
        data.append(analyze(r, stars))
    header = "tic toi p prior hours central nearest_ratio training reserved ppm snr check sap sap_snr sap_test short short_snr short_test wide wide_snr wide_test loo_low loo_high scatter other_dip other_rise scaled"
    out = pd.DataFrame(data, columns=header.split())
    out.to_csv(R / "controls.csv", index=False)
    print(
        out.drop(columns=["short", "wide", "check", "loo_low", "loo_high"])
        .round(3)
        .to_string(index=False)
    )
