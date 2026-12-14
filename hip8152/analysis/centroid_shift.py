"""Forward-model an eclipse at known scan angles and test against control visits."""

import numpy as np
import pandas as pd
from gaia_scan import OFFSET, PATCH, psf
from gaia_windows import read, windows
from independent_flux import H
from scipy.ndimage import map_coordinates
from transit_centroid import fit, pairs, visits

RADII = np.array([10, 25, 50, 100, 200])
DEPTH = 187e-6
SKY = (RADII[:, None, None] * OFFSET[None, :, :]).reshape(-1, 2)


def slope(kernel, row, matrix, sky):
    # Fractional sample response of a template fit. The model is evaluated
    # with a free amplitude, local constant and two position derivatives.
    pos = PATCH - row["sub"]

    def sample(offset):
        return map_coordinates(kernel, 8 * (pos.T - offset[:, None]) + 112, order=1)

    p = sample(np.zeros(2))
    deriv = np.stack(
        [(sample(u) - sample(-u)) / 0.04 for u in 0.02 * np.eye(2)], axis=1
    )
    x = np.column_stack([deriv, p, np.ones_like(p)])
    w = 1 / np.sqrt(np.maximum(p, 0) + 0.001)
    op = np.linalg.pinv(w[:, None] * x) * w
    shifts = row["T"] @ sky.T
    sec = map_coordinates(
        kernel, 8 * (pos.T[:, :, None] - shifts[:, None, :]) + 112, order=1
    )
    # Dimming removes light from the secondary. Convert the fitted displacement
    # in detector samples back to an along-scan displacement in mas.
    return -matrix[0] @ (op[:2] @ sec)


def predict(d, sky=SKY):
    a, _ = windows()
    images = read("img")
    kernel = psf(a[~a.visit.isin(d.loc[d.test, "visit"])])
    forecasts = []
    for r in d[d.hit].itertuples():
        obs = a[a.visit == r.visit].set_index("j")
        assert set(r.ccd) == set(obs.index)
        jac = []
        im = images.iloc[r.visit]
        for j in r.ccd:
            matrix = np.array(
                [
                    [im.sample_size_al[j], im.shear_term_al[j]],
                    [im.shear_term_ac[j], im.sample_size_ac[j]],
                ]
            )
            jac.append(slope(kernel, obs.loc[j], matrix, sky))
        shape = np.clip(0.5 + (0.5 * H - abs(r.dt)) / (0.16 * H), 0, 1)
        depth = DEPTH * shape
        ideal = -sky @ r.design[:2] * depth / (1 - depth)
        empirical = np.average(jac, axis=0, weights=r.weights) * depth
        forecasts.append([ideal, empirical])
    return np.array(forecasts).transpose(1, 2, 0)


def simulate():
    d = fit(visits())
    control = pairs(d)
    responses = predict(d)
    rows = []
    for case, idx in [("pair", [0, 1]), ("central", [1])]:
        c = control[:, idx] if case == "pair" else d.loc[~d.test, ["res"]].to_numpy()
        peaks = np.linalg.norm(c, axis=1)
        limit = np.quantile(peaks, 0.99, method="higher")
        for name, model in zip(["flux_weighted", "image_fit"], responses):
            for sep, block in zip(RADII, model.reshape(len(RADII), len(OFFSET), 2)):
                signal = block[:, idx]
                length = np.linalg.norm(signal, axis=1)
                result = np.linalg.norm(c[None, :, :] + signal[:, None, :], axis=2)
                prob = (result > limit).mean(axis=1)
                rows.append(
                    {
                        "case": case,
                        "model": name,
                        "sep_mas": sep,
                        "threshold_uas": limit * 1e3,
                        "median_uas": np.median(length) * 1e3,
                        "max_uas": length.max() * 1e3,
                        "null_fraction": (peaks > limit).mean(),
                        "mean_flag_fraction": prob.mean(),
                        "best_angle_fraction": prob.max(),
                    }
                )
    return pd.DataFrame(rows)


if __name__ == "__main__":
    result = simulate()
    print(result.round(5).to_string(index=False))
    result.to_csv("centroid_shift.csv", index=False, float_format="%.9g")
