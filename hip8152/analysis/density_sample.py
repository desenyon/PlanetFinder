"""Scrambled Sobol importance integration with no spectroscopic density prior."""

import numpy as np
import pandas as pd
from density_likelihood import CASES, CLOCK, CLOCK2, GRID, axis, flux, normal, raw
from scipy.special import logsumexp
from scipy.stats import qmc


def proposal(u, low, high, center, width):
    # Mix a Gaussian guide with a uniform floor in log space.
    x = np.linspace(np.log(low), np.log(high), 50000)
    g = np.zeros_like(x)
    for value in np.atleast_1d(center):
        g += np.exp(-0.5 * ((x - np.log(value)) / width) ** 2)
    p = 0.8 * g / g.mean() + 0.2
    f = np.r_[0, np.cumsum(0.5 * (p[1:] + p[:-1]) * (x[1] - x[0]))]
    z = np.interp(u, f / f[-1], x)
    return np.exp(z), np.interp(z, x, p) / f[-1]


def samples(label, seed, n=16):
    u = qmc.Sobol(5, scramble=True, seed=seed).random_base2(n)
    center = 0.026 if label == "b" else 0.022
    k, pk = proposal(u[:, 0], 0.005, 0.15, center * np.array([1.0, 1.4, 3.2]), 0.15)
    b = u[:, 1] * (1 + k)
    p = CLOCK[label][0]
    length, pt = proposal(u[:, 2], 1.0e-6, 12, 2.9, 0.18)
    phi = np.pi * length / (24 * p)
    a2 = b**2 + ((1 + k) ** 2 - b**2) / np.sin(phi) ** 2
    rho = (np.sqrt(a2) / axis(p)) ** 3
    # Absolute Jacobian from log duration to log density at fixed k and b.
    jac = 3 * phi / np.tan(phi) * (1 - b * b / a2)
    weights = jac / (pk * pt)
    keep = (rho > 0.08) & (rho < 6)
    data = np.column_stack([rho, k, b, u[:, 3], u[:, 4], length, weights])
    return data[keep]


def likelihood(params, p, sets):
    logs = []
    for j in range(0, len(params), 256):
        arr = params[j : j + 256]
        # Beyond the largest contact, the predicted loss is exactly zero.
        width = min(len(GRID), int(np.ceil(arr[:, 5].max() * 30 / 0.5)) + 3)
        h = np.array([flux(GRID[:width], p, *a[:5]) for a in arr])
        out = []
        for w, v, f in sets:
            model = h * f
            out.append(
                model @ v[:width]
                - 0.5 * np.sum((model @ w[:width, :width]) * model, axis=1)
            )
        logs.append(np.stack(out, axis=1))
    return np.concatenate(logs, axis=0)


def draw(label, seed, n=16):
    samples0 = samples(label, seed, n)
    keys = ["corrected", "aperture", "white", "half", "tenth"]
    sets = [
        (
            *normal(label, name if name in CASES else "corrected"),
            {"half": 0.5, "tenth": 0.1}.get(name, 1.0),
        )
        for name in keys
    ]
    # The same proposal covers normal and diluted signals.
    values = likelihood(samples0, CLOCK[label][0], sets)
    alt = samples0.copy()
    alt[:, 5] *= (CLOCK2[label][0] / CLOCK[label][0]) ** (1 / 3)
    second = likelihood(alt, CLOCK2[label][0], [(*normal(label, "alternate"), 1.0)])
    return samples0, dict(
        zip(keys + ["alternate"], np.column_stack([values, second]).T)
    )


def quantiles(x, wt):
    order = np.argsort(x)
    return np.interp([0.025, 0.16, 0.5, 0.84, 0.975], np.cumsum(wt[order]), x[order])


def summarize(params, logs):
    raw_weight = np.log(params[:, -1]) + logs
    wt = np.exp(raw_weight - logsumexp(raw_weight))
    row = {
        "effective": 1 / (wt @ wt),
        "gain": 2 * max(logs),
        "grazing": wt @ (params[:, 1] + params[:, 2] > 1),
    }
    for j, name in enumerate(["rho", "radius", "impact", "q1", "q2", "hours"]):
        vals = quantiles(params[:, j], wt)
        row.update(
            {name + "_" + k: v for k, v in zip(["025", "16", "50", "84", "975"], vals)}
        )
    return row


def run(label):
    parts = []
    for seed in [2816, 2817, 2818, 2819]:
        parts.append(draw(label, seed, n=17))
    params = np.vstack([a[0] for a in parts])
    rows = []
    for key in parts[0][1]:
        logs = np.concatenate([part[1][key] for part in parts])
        row = summarize(params, logs)
        med = [summarize(x, y[key])["rho_50"] for x, y in parts]
        rows.append(dict(label=label, model=key, median_span=np.ptp(med), **row))
        if key == "corrected":
            np.savez(raw / f"points_{label}.npz", params=params, logs=logs)
    table = pd.DataFrame(rows)
    print(
        table[
            [
                "label",
                "model",
                "effective",
                "gain",
                "median_span",
                "rho_16",
                "rho_50",
                "rho_84",
                "radius_50",
                "impact_50",
                "hours_50",
            ]
        ]
        .round(4)
        .to_string(index=False),
        flush=True,
    )
    return table


if __name__ == "__main__":
    from multiprocessing import Pool

    with Pool(2) as pool:
        frames = pool.map(run, ["b", "c"])
    pd.concat(frames).to_csv("density_fits.csv", index=False, float_format="%.9g")
