from io import StringIO
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize


def table():
    s = Path("raw/polrv").read_text()
    d = pd.read_csv(
        StringIO(s[s.index("\nTKS\t") + 1 :]),
        sep="\t",
        skiprows=[1, 2],
        comment="#",
        na_values=[" "],
    )
    for k in ["BJD", "RVel", "e_RVel", "SHK"]:
        d[k] = pd.to_numeric(d[k], errors="coerce")
    return d.dropna(subset=["BJD", "RVel", "e_RVel"])


orbits = [
    (10.751014, 1393.0855),
    (19.6055, 1398.2917),
    (5.839272260605495, 1387.2586783357426),
]


def fit(data, trend=0, activity=False, free=False, output=True, covariate=None):
    t = data.BJD.values - 2457000
    y = data.RVel.values
    sig = data.e_RVel.values
    instr, inst = np.unique(data.Inst, return_inverse=True)
    phase = np.stack([2 * np.pi * (t - e) / p for p, e in orbits], axis=1)
    cols = [*np.eye(len(instr))[inst].T]
    cols.extend([((t - t.mean()) / 365.25) ** k for k in range(1, trend + 1)])
    if covariate is not None:
        controls = np.asarray(covariate, dtype=float)
        if controls.ndim not in (1, 2) or len(controls) != len(data):
            raise ValueError("Expected a vector or matrix with one row per exposure")
        cols.extend(controls.reshape(len(data), -1).T)
    if activity:
        cols.append((data.SHK.values - np.nanmean(data.SHK.values)) * 100)
    cols.extend(-np.sin(phase).T)
    if free:
        cols.append(np.cos(phase[:, 2]))
    X = np.array(cols).T

    def likelihood(logj, full=False):
        var = sig**2 + np.exp(2 * logj)[inst]
        w = 1 / var
        cov = np.linalg.inv((X.T * w) @ X)
        bet = cov @ (X.T @ (y * w))
        r = y - X @ bet
        if full:
            return bet, np.sqrt(np.diag(cov)), r, w
        return (np.sum(r * r * w + np.log(var)) - np.linalg.slogdet(cov)[1]) / 2

    res = minimize(
        likelihood,
        np.zeros(len(instr)),
        method="L-BFGS-B",
        bounds=[(-6, 4)] * len(instr),
    )
    if not res.success:
        raise RuntimeError(res.message)
    b, se, r, w = likelihood(res.x, True)
    if output:
        print(
            trend,
            activity,
            free,
            "n",
            len(y),
            instr,
            "j",
            np.exp(res.x).round(2),
            "K",
            b.round(3),
            "err",
            se.round(3),
            "sig",
            (b / se).round(2),
        )
    return b, se, r, w


if __name__ == "__main__":
    d = table()
    print(d.groupby("Inst").BJD.agg(["min", "max", "count"]))
    for tr in range(3):
        fit(d, tr)
    fit(d.dropna(subset=["SHK"]), 1, True)
    fit(d, 1, free=True)
