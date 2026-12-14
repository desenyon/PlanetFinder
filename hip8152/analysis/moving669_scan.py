"""Scan signed orbital tracks with a permutation null preserving observing seasons."""

import itertools

import numpy as np
import pandas as pd
from moving669_orders import (
    BANDS,
    CORE,
    DX,
    SEARCH,
    VEL,
    compress,
    keck,
    library,
    raw,
)
from scipy.sparse import csr_matrix
from toi669_inputs import E, P

SEED = 66932


def grid():
    return np.array(
        list(itertools.product([1, 2], np.r_[-90:0:5, 5:91:5], np.arange(-50, 51, 2.5)))
    )


def tracks(t, params):
    factor, k, gamma = params.T
    return gamma[:, None] - k[:, None] * np.sin(
        2 * np.pi * (t[None, :] - E) / (factor[:, None] * P)
    )


def interpolate(v):
    u = (v - VEL[0]) / DX
    j = np.floor(u).astype(int)
    assert j.min() >= 0 and j.max() + 1 < len(VEL)
    return j, u - j


def bank(spectrum):
    # Index increases with redshift. Positive v reads from lower wavelength.
    return np.ascontiguousarray(
        np.lib.stride_tricks.sliding_window_view(spectrum, len(CORE))[::-1]
    )


def data():
    guide = library()
    visits, records = keck(guide)
    g = compress(visits, records, guide, "orders")
    idx = np.unique(np.concatenate([q[1] for q in g]))
    d = visits.iloc[idx].reset_index(drop=True)
    g = [(k, np.searchsorted(idx, j), r, s, q, m) for k, j, r, s, q, m in g]
    assert len(idx) == 58 and d.night.is_unique
    with np.load(raw / "moving669_lib.npz") as z:
        spec = z["spectra"][:, : len(BANDS)]
    return d, g, spec


def correlations(d, g, spec):
    a = np.zeros((len(SEARCH), len(d), len(VEL)))
    for j, idx, r, sd, _, _ in g:
        target = r / sd[:, None] ** 2
        for k, t in enumerate(spec[: len(SEARCH), j]):
            a[k, idx] += target @ bank(t).T
    return a


def seasons(block):
    return [np.where(block == j)[0] for j in np.unique(block)]


def permute(cube, vel, block, nperm=999):
    # For a fixed track each season is a square assignment matrix, with
    # spectra as rows and velocity predictions as columns. Double centering
    # gives the exact permutation variance for a sum of matched entries.
    rng = np.random.default_rng(SEED)
    j, f = interpolate(vel)
    vec = np.zeros((nperm + 1, len(cube) * len(vel)))
    variance = np.zeros((len(cube), len(vel)))
    for group in seasons(block):
        n = len(group)
        assert n >= 2
        a = cube[:, group]
        z = (
            a[:, :, j[:, group]] * (1 - f[:, group])
            + a[:, :, j[:, group] + 1] * f[:, group]
        )
        z -= z.mean(axis=1, keepdims=True)
        z -= z.mean(axis=-1, keepdims=True)
        variance += np.sum(z * z, axis=(1, 3)) / (n - 1)
        cols = np.stack([np.arange(n)] + [rng.permutation(n) for _ in range(nperm)])
        ids = cols + np.arange(n) * n
        mapping = csr_matrix(
            (np.ones(ids.size), ids.ravel(), np.arange(0, ids.size + 1, n)),
            shape=(nperm + 1, n * n),
        )
        vec += mapping @ z.transpose(1, 3, 0, 2).reshape(n * n, -1)
    sd = np.sqrt(variance)
    return vec.reshape(nperm + 1, len(cube), len(vel)) / sd, sd


def operator(v):
    # Apply the same statistic to additions to the measured spectra with
    # the calibration frozen. Center correlations across nights beforehand.
    j, f = interpolate(v)
    ij = j + np.arange(v.shape[1]) * len(VEL)
    col = np.stack([ij, ij + 1], axis=-1).ravel()
    val = np.stack([1 - f, f], axis=-1).ravel()
    return csr_matrix(
        (val, col, np.arange(0, len(val) + 1, 2 * v.shape[1])),
        shape=(len(v), v.shape[1] * len(VEL)),
    )


def centered(cube, block):
    result = cube.copy()
    for idx in seasons(block):
        result[..., idx, :] -= result[..., idx, :].mean(axis=-2, keepdims=True)
    return result


def scan(d, g, spec):
    models = grid()
    vel = tracks(d.t.to_numpy(), models)
    block = d.block.to_numpy()
    cube = correlations(d, g, spec)
    dist, sd = permute(cube, vel, block)
    scores = dist[0]
    statistic = (operator(vel) @ centered(cube, block).reshape(len(cube), -1).T).T
    np.testing.assert_allclose(statistic / sd, scores, atol=1e-10)
    maxima = dist[1:].max(axis=(1, 2))
    cutoff = np.quantile(maxima, 0.99, method="higher")
    rows = []
    for k, name in enumerate(SEARCH):
        for factor in [1, 2]:
            z = np.where(models[:, 0] == factor, scores[k], -np.inf)
            j = z.argmax()
            rows.append(
                {
                    "template": name,
                    "multiplier": factor,
                    "K_kms": models[j, 1],
                    "offset_kms": models[j, 2],
                    "score": z[j],
                    "search_tail": (1 + sum(maxima >= z[j])) / len(dist),
                    "null_p99": cutoff,
                }
            )
    result = pd.DataFrame(rows).sort_values("score", ascending=False)
    print(result.round(4).to_string(index=False), flush=True)
    result.to_csv("moving669_peaks.csv", index=False, float_format="%.9g")
    np.savez(
        raw / "moving669_scan.npz",
        sd=sd,
        scores=scores,
        cutoff=cutoff,
        t=d.t,
        block=block,
        models=models,
        maxima=maxima,
    )
    return scores, sd, cutoff


if __name__ == "__main__":
    scan(*data())
