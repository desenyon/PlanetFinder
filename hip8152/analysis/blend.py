"""Two-band companion screen. Velocities are relative to the HIP 8152 lines."""

from itertools import product

import numpy as np
import pandas as pd
from ground import hip

from blend_input import INJECT, PAD, PRIMARY, SEARCH, STEP, corr, prepare

K = np.r_[np.arange(-120, -9, 2), np.arange(10, 121, 2)]
G = np.arange(-80, 81)
V = np.arange(-100, 100 + STEP, STEP)
RATIOS = [0.0002, 0.001, 0.003, 0.01, 0.03, 0.1]
TRACKS = np.array(list(product([-100, -40, -10, 10, 40, 100], [-50, 0, 50])))
STILL = np.array([-80, -40, -15, 15, 40, 80])


def shifted(z, lags):
    # Shift a high-pass spectrum by an integer number of log-wavelength bins.
    return z[np.arange(PAD, len(z) - PAD)[None, :] - np.asarray(lags)[:, None]]


def response(y, refs, primary, nlag):
    # Project out scale, small shift and width variations of the primary.
    grad = np.gradient(primary)
    q = np.linalg.qr(np.stack([primary, grad, np.gradient(grad)], axis=1))[0]
    residual = y - (y @ q) @ q.T
    return np.stack([corr(residual, refs[name], nlag) for name in SEARCH], axis=1)


def standardize(x):
    bg = x[..., abs(V) >= 12]
    center = np.median(bg, axis=-1, keepdims=True)
    noise = 1.4826 * np.median(abs(bg - center), axis=-1, keepdims=True)
    return (x - center) / noise


def stationary(bands):
    results = []
    for y, refs in bands:
        primary = refs[PRIMARY][PAD:-PAD]
        spectra = np.vstack(
            [
                y.mean(axis=0),
                *[shifted(refs[n], np.rint(STILL / STEP).astype(int)) for n in INJECT],
            ]
        )
        results.append(response(spectra, refs, primary, 200))
    # axes: spectrum, band, search star, velocity
    c = np.stack(results, axis=1)

    def peaks(x):
        z = standardize(x).min(axis=0)
        z[:, abs(V) < 12] = -np.inf
        return z

    z = peaks(c[0])
    rows = []
    for i, name in enumerate(SEARCH):
        j = z[i].argmax()
        rows.append({"template": name, "velocity": V[j], "score": z[i, j]})
    summary = []
    for i, name in enumerate(INJECT):
        for f in RATIOS:
            found = 0
            for j, v in enumerate(STILL):
                q = peaks(c[0] + f * c[1 + i * len(STILL) + j])
                a, b = np.unravel_index(q.argmax(), q.shape)
                found += int(q[a, b] >= 5 and abs(V[b] - v) <= 3)
            summary.append(
                {"injected": name, "ratio": f, "found": found, "total": len(STILL)}
            )
    return rows, summary


def phases(t):
    p, e, _ = hip["short"]
    return -np.sin(2 * np.pi * (t - e) / p)


def scramble(t, rng):
    # Permute whole nights among nights of the same multiplicity.
    index = np.arange(len(t))
    nights = np.floor(t)
    _, counts = np.unique(nights, return_counts=True)
    for n in np.unique(counts):
        blocks = np.flatnonzero(
            np.isin(nights, np.unique(nights)[counts == n])
        ).reshape(-1, n)
        index[blocks] = rng.permutation(blocks)
    return index


def scan(c, phase):
    # c axes: visit, band, search star, velocity (-200 to +200 in 0.5 km/s bins)
    # Gamma is sampled every second bin. Index all K curves for one visit at a time.
    offsets = 240 + np.rint(phase[:, None] * K / STEP).astype(int)
    tracks = np.zeros((len(K), 2, 3, len(G)))
    for row, ix in zip(c, offsets):
        windows = np.lib.stride_tricks.sliding_window_view(row, 321, axis=-1)[..., ::2]
        tracks += windows.transpose(2, 0, 1, 3)[ix]
    score = tracks.min(axis=1) / np.sqrt(len(c))
    return score


def maximum(score):
    i, j, k = np.unravel_index(score.argmax(), score.shape)
    return score[i, j, k], K[i], SEARCH[j], G[k]


def moving(t, bands, draws=999):
    phase = phases(t)
    residual = []
    for y, refs in bands:
        mean = y.mean(axis=0)
        residual.append(response(y - mean, refs, mean, 400))
    raw = np.stack(residual, axis=1)
    scale = raw.std(axis=(0, 3), keepdims=True)
    c = raw / scale
    obs = scan(c, phase)
    top, k, star, g = maximum(obs)
    print("Peak", top, k, star, g, flush=True)
    rng = np.random.default_rng(8152)
    null = np.array([scan(c, phase[scramble(t, rng)]).max() for _ in range(draws)])
    threshold = np.quantile(null, 0.99, method="higher")
    print("Null", np.quantile(null, [0.5, 0.9, 0.99]), flush=True)
    rows = []
    for j, name in enumerate(SEARCH):
        a, b = np.unravel_index(obs[:, j, :].argmax(), (len(K), len(G)))
        value = obs[a, j, b]
        # Omit one night, recenter remaining data and evaluate at the original peak.
        retained = []
        for night in np.unique(np.floor(t)):
            keep = np.floor(t) != night
            v = c[keep]
            retained.append(scan(v - v.mean(axis=0), phase[keep])[a, j, b])
        rows.append(
            {
                "template": name,
                "K": K[a],
                "gamma": G[b],
                "score": value,
                "threshold": threshold,
                "global_tail": (1 + np.sum(null >= value)) / (draws + 1),
                "loo_min": min(retained),
                "loo_max": max(retained),
            }
        )
    # Injection bank. Projection and cross-correlation are linear at fixed
    # primary basis and noise scale. Recenter after adding the shifted light.
    lags = np.rint((TRACKS[:, 0, None] * phase + TRACKS[:, 1, None]) / STEP).astype(int)
    unique, idx = np.unique(lags.ravel(), return_inverse=True)
    summary = []
    for name in INJECT:
        bank = []
        for y, refs in bands:
            pieces = []
            for batch in np.array_split(unique, int(np.ceil(len(unique) / 16))):
                s = shifted(refs[name], batch)
                pieces.append(response(s, refs, y.mean(axis=0), 400))
            bank.append(np.concatenate(pieces))
        bank = np.stack(bank, axis=1)
        for ratio in RATIOS:
            found = []
            for (kin, gin), indices in zip(TRACKS, idx.reshape(lags.shape)):
                fake = bank[indices]
                # Noise and signal have the same continuum dilution factor.
                sim = c + ratio * (fake - fake.mean(axis=0)) / scale
                peak, khat, _, ghat = maximum(scan(sim, phase))
                found.append(
                    peak > threshold and abs(kin - khat) <= 3 and abs(gin - ghat) <= 3
                )
            found = np.asarray(found)
            summary.append(
                dict(
                    injected=name,
                    ratio=ratio,
                    found=found.sum(),
                    total=len(found),
                    **{
                        "K" + str(k): found[abs(TRACKS[:, 0]) == k].sum()
                        for k in (10, 40, 100)
                    },
                )
            )
        print("Injected", name, flush=True)
    return rows, summary


def run():
    t, bands = prepare()
    for label, (results, recovery) in [
        ("stationary", stationary(bands)),
        ("moving", moving(t, bands)),
    ]:
        for suffix, rows in [("peaks", results), ("recovery", recovery)]:
            d = pd.DataFrame(rows)
            print(d.round(4).to_string(index=False))
            d.to_csv(
                "blend_" + label + "_" + suffix + ".csv",
                index=False,
                float_format="%.7g",
            )


if __name__ == "__main__":
    run()
