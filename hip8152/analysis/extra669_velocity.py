"""Compare fixed b and b+c waveforms with one free offset per instrument/site."""

import numpy as np
import pandas as pd
from extra669_spectra import predicted, raw

BANDS = {
    "primary": (4700, 5700),
    "blue": (4700, 5200),
    "green": (5200, 5700),
    "red": (5700, 6500),
}


def stats(data, orders, key):
    lo, hi = BANDS[key]
    group = orders[
        (orders.center > lo) & (orders.center < hi) & orders.id.isin(data.id)
    ]

    def array(col):
        a = group.pivot(index="id", columns="order", values=col).loc[data.id].values
        assert np.isfinite(a).all()
        return a

    v, e, gain = map(array, ["v", "err", "gain"])
    # Same weight vector for each date so a fixed template imperfection
    # or fixed order offset cancels exactly from differences.
    wt = 1 / np.mean(e * e, axis=0)
    wt /= wt.sum()
    dates = data.date.unique()
    expected = np.array([data.b_ms, data.c_ms])
    t = data.btjd.to_numpy()
    alt = predicted(t + data.stamp_delta_s.fillna(0).to_numpy() / 86400)
    dt_effect = abs(alt - expected).max()
    rows = []
    ensembles = []
    for day in dates:
        mask = (data.date == day).values
        n = sum(mask)
        obs = v[mask] @ wt
        err = np.linalg.norm(e[mask] * wt) / n
        scatter = np.std(obs, ddof=1) if n > 1 else np.nan
        b, c = expected[:, mask].mean(axis=1)
        ensembles.append(v[mask].mean(axis=0))
        rows.append(
            {
                "site": data.site.iloc[0],
                "band": key,
                "date": day,
                "orders": len(wt),
                "spectra": n,
                "relative_ms": np.mean(obs),
                "formal_ms": err,
                "rms_ms": scatter,
                "sigma_ms": max(err, scatter / np.sqrt(n)),
                "gain": np.mean(gain[mask] @ wt),
                "b_ms": b,
                "c_ms": c,
                "max_stamp_effect_ms": dt_effect,
            }
        )
    tab = pd.DataFrame(rows)
    if len(tab) == 1:
        return rows, None
    # Order jackknife on the change between nights. With two dates the
    # per-night independent contribution to that error is indeterminate.
    # Report separately from fit errors rather than counting it twice.
    mat = np.array(ensembles)
    jk = (mat @ wt[:, None] - mat * wt) / (1 - wt)
    jkerr = np.std(jk - jk[:1], axis=1) * np.sqrt(len(wt) - 1)
    for j, row in enumerate(rows):
        row["order_jk_delta_ms"] = jkerr[j]

    def profile(y):
        w = 1 / tab.sigma_ms.to_numpy() ** 2
        g = w @ y / sum(w)
        return sum(w * (y - g) ** 2)

    y = tab.relative_ms.to_numpy()
    b = tab.b_ms.to_numpy()
    c = tab.c_ms.to_numpy()
    f0 = profile(y - b)
    f1 = profile(y - b - c)
    expect = np.sqrt(profile(c))
    summary = {
        "site": data.site.iloc[0],
        "band": key,
        "nights": len(dates),
        "orders": len(wt),
        "observed_delta_ms": y[-1] - y[0],
        "b_delta_ms": b[-1] - b[0],
        "c_delta_ms": c[-1] - c[0],
        "sigma_delta_ms": np.hypot(*tab.sigma_ms.values[[0, -1]]),
        "order_jk_delta_ms": jkerr[-1],
        "chi2_b": f0,
        "chi2_bc": f1,
        "expected_sigma": expect,
        "required_epoch_5sigma_ms": np.linalg.norm(c - c.mean()) / 5,
    }
    return rows, summary


def run():
    d = pd.read_csv("extra669_spectra.csv")
    o = pd.read_csv(raw / "extra669_orders.csv")
    assert set(d[d.usable].id) == set(o.id)
    nights = []
    models = []
    for _, data in d[d.usable].groupby("site"):
        for key in BANDS:
            rows, summary = stats(data, o, key)
            nights.extend(rows)
            if summary is not None:
                models.append(summary)
    tab = pd.DataFrame(nights)
    fits = pd.DataFrame(models)
    print(tab[tab.band == "primary"].round(3).to_string(index=False))
    print(fits.round(3).to_string(index=False))
    tab.to_csv("extra669_nights.csv", index=False, float_format="%.8g")
    fits.to_csv("extra669_models.csv", index=False, float_format="%.8g")


if __name__ == "__main__":
    run()
