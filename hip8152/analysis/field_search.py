"""Gaia test for a stationary source near the 2019 apparent position of HIP 8152."""

from pathlib import Path

import numpy as np
import pandas as pd
from field_motion import track
from gaia_scan import LEVELS, grid, pixels, predictor, psf
from gaia_windows import windows
from scipy.ndimage import map_coordinates


def test_grid():
    root = Path(__file__).resolve().parents[1] / "measurements"
    axis = np.deg2rad(pd.read_csv(root / "gem_sky.csv").red_axis_deg[0])
    r = pd.read_csv(root / "gem_fit.csv").radius[0] * 1000
    red = r * np.array([np.sin(axis), np.cos(axis)])
    base = np.mgrid[-750:751:75, -750:751:75].reshape(2, -1).T
    base = base[np.linalg.norm(base, axis=1) <= 750]
    off = base + 37.5
    # Include all interstitial points with four neighbors in the disk.
    corners = np.array([[1, 1], [1, -1], [-1, 1], [-1, -1]]) * 37.5
    off = off[np.max(np.linalg.norm(off[:, None, :] + corners, axis=2), axis=1) <= 750]
    return np.vstack([base, red, -red]), off


def shifts(d, xy):
    return np.einsum(
        "nij,nkj->nki",
        np.stack(d["T"]),
        xy[None, :, :] + np.stack(d.motion)[:, None, :],
    )


def coverage(d, xy):
    loc = shifts(d, xy) + np.stack(d["sub"])[:, None, :]
    inside = (abs(loc) < [6.5, 3.5]).all(axis=-1)
    groups = np.stack(
        [inside[d.group == k].any(axis=0) for k in sorted(d.group.unique())]
    )
    return np.array([groups[i::2].sum(axis=0) for i in [0, 1]])


def templates(d, xy):
    pos = grid(d) - np.stack(d.center)[:, None, :]
    loc = shifts(d, xy)
    out = np.empty((len(d), pos.shape[1], len(xy)))
    for _, part in d.groupby("group"):
        pick = part.index
        delta = pos[pick, :, None, :] - loc[pick, None, :, :]
        kernel = psf(d.drop(pick))
        out[pick] = map_coordinates(
            kernel, 8 * delta.transpose(3, 0, 1, 2) + 112, order=1
        )
    return out


def stats(d, search, inject):
    d = d.reset_index(drop=True)
    g = d.group.to_numpy()
    op = predictor(d, g)
    res = op @ pixels(d)
    scale = 1.4826 * np.median(abs(res - np.median(res, axis=0)), axis=0)
    weight = 1 / np.maximum(scale, 1e-6) ** 2
    full = templates(d, inject)
    kernel = full[:, :, : len(search)]
    center = np.einsum("p,nph->nh", weight, kernel) / weight.sum()
    w = weight[None, :, None] * (kernel - center[:, None, :])
    response = (op @ full.reshape(len(d), -1)).reshape(full.shape)
    observed = []
    transfer = []
    for k in sorted(np.unique(g)):
        i = g == k
        mat = w[i].reshape(-1, len(search)).T / np.sqrt(i.sum())
        observed.append(mat @ res[i].ravel())
        transfer.append(mat @ response[i].reshape(-1, len(inject)))
    return np.array(observed), np.array(transfer)


def score(a):
    return a.sum(axis=0) / np.maximum(np.linalg.norm(a, axis=0), 1e-20)


def run():
    d, _ = windows()
    motion, geo = track(d)
    d["motion"] = list(motion)
    xy, off = test_grid()
    c = coverage(d, xy)
    use = c.min(axis=0) >= 5
    search = xy[use]
    off = off[coverage(d, off).min(axis=0) >= 5]
    inject = np.vstack([search, off])
    rng = np.random.default_rng(8152)
    halves = [stats(half, search, inject) for _, half in d.groupby("half")]
    null = []
    for x, _ in halves:
        signs = rng.choice([-1, 1], size=(3999, len(x)))
        null.append((signs @ x) / np.linalg.norm(x, axis=0))
    tops = np.minimum(*null).max(axis=1)
    cutoff = np.quantile(tops, 0.99, method="higher")
    obs = np.stack([score(x) for x, _ in halves])
    best = obs.min(axis=0).argmax()
    geo.update(
        grid_points=len(xy) - 2,
        eligible_grid=use[:-2].sum(),
        eligible_off=len(off),
        threshold=cutoff,
    )
    rows = []
    for name, i in [
        ("maximum", np.where(use)[0][best]),
        ("red", len(xy) - 2),
        ("opposite", len(xy) - 1),
        ("origin", np.argmin(np.linalg.norm(xy, axis=1))),
    ]:
        row = {
            "site": name,
            "east_mas": xy[i, 0],
            "north_mas": xy[i, 1],
            "groups_a": c[0, i],
            "groups_b": c[1, i],
        }
        if use[i]:
            v = obs[:, use[:i].sum()]
            row.update(
                score_a=v[0],
                score_b=v[1],
                global_tail=(1 + (tops >= v.min()).sum()) / 4000,
            )
        rows.append(row)
    recovery = []
    diagnostics = []
    for level in LEVELS:
        sim = np.minimum(*[score(x[:, :, None] + level * 1e-6 * t) for x, t in halves])
        diff = np.linalg.norm(search[sim.argmax(axis=0)] - inject, axis=1)
        passed = (diff <= 100) & (sim.max(axis=0) > cutoff)
        # Post hoc: distinguish self-normalization from location errors.
        frozen = np.minimum(
            *[
                (x[:, :, None] + level * 1e-6 * t).sum(axis=0)
                / np.linalg.norm(x, axis=0)[:, None]
                for x, t in halves
            ]
        )
        other = np.linalg.norm(search[frozen.argmax(axis=0)] - inject, axis=1)
        diagnostics.append(
            {
                "flux_ppm": level,
                "trials": len(inject),
                "above": (sim.max(axis=0) > cutoff).sum(),
                "recovered": passed.sum(),
                "frozen_above": (frozen.max(axis=0) > cutoff).sum(),
                "frozen_recovered": (
                    (other <= 100) & (frozen.max(axis=0) > cutoff)
                ).sum(),
            }
        )
        for label, section in [
            ("grid", slice(0, use[:-2].sum())),
            ("off_grid", slice(len(search), None)),
        ]:
            r = np.linalg.norm(inject[section], axis=1)
            for lo, hi in [(0, 250), (250, 500), (500, 751)]:
                mask = (r >= lo) & (r < hi)
                recovery.append(
                    {
                        "sample": label,
                        "inner_mas": lo,
                        "outer_exclusive_mas": hi,
                        "flux_ppm": level,
                        "trials": mask.sum(),
                        "recovered": passed[section][mask].sum(),
                    }
                )
    return {
        "diagnostics": pd.DataFrame(diagnostics),
        "geometry": pd.DataFrame([geo]),
        "positions": pd.DataFrame(rows),
        "recovery": pd.DataFrame(recovery),
    }


if __name__ == "__main__":
    for name, df in run().items():
        print(df.round(4).to_string(index=False))
        df.to_csv("field_" + name + ".csv", index=False, float_format="%.9g")
