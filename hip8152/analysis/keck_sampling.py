"""Separate the influence of Keck night selection from reference-star subtraction."""

import numpy as np
import pandas as pd
from keck_reference import center, fit, load, orbits, projection
from scipy.stats import f


def partitions(target, broad, strict):
    # Evaluate the broad and tight corrections on identical matched dates.
    ref = [r.reindex(target.date) for r in (broad, strict)]
    available = np.array([r.count(axis=1) >= 5 for r in ref])
    assert np.all(~available[1] | available[0])
    group = available.sum(axis=0)
    common = target[group == 2]
    _, _, _, w = fit(common, output=False)
    op = projection(common, w)
    overlap = []
    for name, r in zip(["broad", "strict"], ref):
        shift = r[group == 2].median(axis=1).to_numpy()
        a = common.copy()
        a["RVel"] -= shift
        b, se, *_ = fit(a, output=False)
        overlap.append(
            {
                "panel": name,
                "n": len(common),
                "original_ms": op @ common.RVel,
                "reference_ms": op @ shift,
                "corrected_ms": b[-1],
                "corrected_se": se[-1],
            }
        )
    t = target.BJD.to_numpy() - 2457000
    vel = target.RVel.to_numpy()
    b, se, _, w = fit(target, output=False)
    clocks = np.column_stack([-np.sin(2 * np.pi * (t - e) / p) for p, e in orbits])
    nuisance = np.column_stack([np.ones(len(t)), clocks[:, :2]])

    def solve(design, y):
        op = np.linalg.solve((design.T * w) @ design, design.T * w)
        beta = op @ y
        return beta, y - design @ beta, op

    _, x, _ = solve(nuisance, clocks[:, 2])
    _, y, _ = solve(nuisance, vel)
    info = w * x**2
    partial = w * x * y / info.sum()
    np.testing.assert_allclose(partial.sum(), b[-1], atol=1e-8)
    labels = np.eye(3)[group]
    adj = np.column_stack([labels, clocks[:, :2]])
    _, r0, _ = solve(np.column_stack([adj, clocks[:, 2]]), vel)
    design = np.column_stack([adj, labels * clocks[:, 2, None]])
    coeff, r1, op = solve(design, vel)
    dof = len(vel) - design.shape[1]
    scale = (w @ r1**2) / dof
    stat = (w @ (r0**2 - r1**2)) / 2 / scale
    err = np.sqrt((op**2) @ (1 / w) * scale)
    rows = []
    for i, name in enumerate(["sparse", "broad_only", "both"]):
        keep = group == i
        rows.append(
            {
                "group": name,
                "visits": keep.sum(),
                "information_fraction": info[keep].sum() / info.sum(),
                "contribution_ms": partial[keep].sum(),
                "overall_ms": b[-1],
                "overall_se": se[-1],
                "group_ms": coeff[-3 + i],
                "group_se": err[-3 + i],
                "F": stat,
                "dof": dof,
                "tail": f.sf(stat, 2, dof),
            }
        )
    return pd.DataFrame(rows), pd.DataFrame(overlap)


if __name__ == "__main__":
    target, panel = load()
    for name, d in zip(
        ["sampling", "overlap"], partitions(target, center(panel, 10), center(panel, 5))
    ):
        print(d.round(5).to_string(index=False))
        d.to_csv("keck_reference_" + name + ".csv", index=False, float_format="%.9g")
