"""Stress test the moving search with broadened, off-grid companion spectra."""

import numpy as np
import pandas as pd

from blend import INJECT, STEP, maximum, phases, response, scan, shifted
from blend_input import prepare


def broaden(z, vsini):
    if not vsini:
        return z
    # Classical rotational broadening with linear limb darkening, epsilon=0.6.
    eps = 0.6
    x = np.arange(-vsini, vsini + STEP, STEP) / vsini
    u = np.clip(1 - x * x, 0, 1)
    kernel = 2 * (1 - eps) * np.sqrt(u) + np.pi * eps * u / 2
    return np.convolve(z, kernel / kernel.sum(), mode="same")


def simulate(t, bands, threshold):
    phase = phases(t)
    # All coordinates fall midway between search bins. Refine the injected
    # shift by linear interpolation and rebuild the mean and scatter each time.
    for name in INJECT:
        for k, g in [(-41, -49.5), (41, 0.5), (101, 50.5)]:
            lags = (k * phase + g) / STEP
            whole = np.floor(lags).astype(int)
            alpha = (lags - whole)[:, None]
            for speed in (0, 10):
                models = []
                for y, refs in bands:
                    z = broaden(refs[name], speed)
                    models.append(
                        (1 - alpha) * shifted(z, whole) + alpha * shifted(z, whole + 1)
                    )
                for ratio in (0.001, 0.003):
                    samples = []
                    for (y, refs), fake in zip(bands, models):
                        trial = (y + ratio * fake) / (1 + ratio)
                        mean = trial.mean(axis=0)
                        samples.append(response(trial - mean, refs, mean, 400))
                    a = np.stack(samples, axis=1)
                    c = a / a.std(axis=(0, 3), keepdims=True)
                    score, khat, _, ghat = maximum(scan(c, phase))
                    found = (
                        score > threshold and abs(k - khat) <= 3 and abs(g - ghat) <= 3
                    )
                    yield {
                        "injected": name,
                        "vsini": speed,
                        "ratio": ratio,
                        "K": k,
                        "gamma": g,
                        "found": int(found),
                        "fit_K": khat,
                        "fit_gamma": ghat,
                        "score": score,
                    }


if __name__ == "__main__":
    threshold = pd.read_csv("blend_moving_peaks.csv").threshold.iloc[0]
    df = pd.DataFrame(simulate(*prepare(), threshold))
    print(df.groupby(["ratio", "vsini"]).found.agg(["sum", "size"]))
    df.to_csv("blend_rotation.csv", index=False, float_format="%.7g")
