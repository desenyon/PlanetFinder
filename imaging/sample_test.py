"""Check the Fourier approximation by shifting the measured CCD windows themselves."""

import numpy as np
import pandas as pd

from imaging.angles import SID, proj


def inject_profiles():
    t = pd.read_csv("target_visits.csv")
    b = (
        pd.read_parquet("raw/field.parquet", filters=[("source_id", "=", SID)])
        .set_index("transit_id")
        .loc[t.transit_id]
    )

    def v(key):
        return np.stack([r[2:10] for r in b[key]])

    ok = (
        (v("ccd_proc_flags") == 0)
        & (v("gates") == 0)
        & (v("n_samp_al") == 18)
        & (v("n_samp_ac") == 1)
    )
    x = np.zeros((len(t), 8, 18))
    for i, j in zip(*np.where(ok)):
        x[i, j] = b.iloc[i].af19_samples[1 + j]
    # Edge continuation to minimize wraparound. Frequencies are in cycles/sample.
    f = np.fft.rfft(np.pad(x, ((0, 0), (0, 0), (9, 9)), mode="edge"), axis=2)
    hz = np.fft.rfftfreq(36)
    theta = np.radians(t.theta.to_numpy())
    phase = proj(theta)
    angles = np.arange(0, 180, 3)
    H = 3

    def shape(y):
        z = np.fft.rfft(y, axis=-1)
        return 2 * np.log(
            np.maximum(abs(z[:, :, :, H]), 1e-9) / np.maximum(abs(z[:, :, :, 1]), 1e-9)
        )

    original = shape(x[None, :])
    z = pd.read_csv("scan3.csv", index_col=0)
    controls = z[
        (z.index != SID)
        & (z.n >= 45)
        & (z.ruwe < 1.25)
        & (z.mp == 0)
        & (z.mag < 15.2)
        & (z.color.between(0.35, 1.3))
    ]
    xy = controls[["c", "s"]].values
    bias = np.median(xy, axis=0)
    cutoff = np.linalg.norm(xy - bias, axis=1).max()
    baseline = z.loc[SID, ["c", "s"]].values - bias
    rows = []
    for mas in [24, 30, 40, 50, 75, 100]:
        dx = (
            mas
            * np.cos(
                theta[None, :, None, None] - np.radians(angles)[:, None, None, None]
            )
            / t.step.values[None, :, None, None]
        )
        for dm in [0, 1, 1.5, 2, 2.3, 2.5, 2.6, 3, 3.5, 4]:
            frac = 1 / (1 + 10 ** (0.4 * dm))
            arg = -2j * np.pi * dx * hz
            blend = (1 - frac) * np.exp(-frac * arg) + frac * np.exp((1 - frac) * arg)
            shifted = np.fft.irfft(f[None, :, :, :] * blend, n=36, axis=-1)[
                :, :, :, 9:27
            ]
            pert = shape(shifted) - original
            delta = (
                np.nanmedian(np.where(ok[None, :, :], pert, np.nan), axis=2) @ phase.T
            )
            r = np.linalg.norm(delta + baseline, axis=1)
            rows.append([mas, dm, np.mean(r > cutoff), np.min(r), np.max(r), cutoff])
    g = pd.DataFrame(rows, columns=["mas", "dm", "fraction", "min", "max", "limit"])
    g.to_csv("profile_injection.csv", index=False)
    print(g.query("mas==50").round(4).to_string(index=False))
    print(g.query("fraction>=.95").groupby("mas").dm.max())


if __name__ == "__main__":
    inject_profiles()
