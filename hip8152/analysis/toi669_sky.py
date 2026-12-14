"""Test independent ASAS-SN photometry for dips, rotation and its harmonics."""

import numpy as np
import pandas as pd
from ground import phase
from patrol_flux import select
from toi669_inputs import CLOCK, E, P, raw, shape


def data(star, cut):
    a = pd.read_csv(raw / f"sky{star}.csv", comment="#")
    assert not a.duplicated(["camera", "image_num"]).any()
    d = select(a.assign(t=a.bjd - 2457000), cut).copy()
    d["season"] = np.floor((d.t - 180) / 365.25)
    group = d.groupby(["band", "camera", "field", "season"]).flux
    med = group.transform("median")
    d["frac"] = d.flux / med - 1
    d["sigma"] = d.flux_err / med
    d["group"] = group.ngroup()
    mad = d.groupby("group").frac.transform(lambda a: np.median(abs(a))) * 1.4826
    use = (group.transform("size") >= 15) & (abs(d.frac) < 6 * np.maximum(mad, d.sigma))
    return d[use].copy()


def project(d, lunar=False):
    err = d.sigma.to_numpy()
    inv = 1 / np.maximum(err, np.median(err) / 2)
    group = np.unique(d.group, return_inverse=True)[1]
    x = np.eye(group.max() + 1)[group] * inv[:, None]
    x = x / np.linalg.norm(x, axis=0)
    if lunar:
        arg = 2 * np.pi * d.t.to_numpy() / 29.53059
        for k in [1, 2, 3, 4]:
            x = np.column_stack([x, inv * np.cos(k * arg), inv * np.sin(k * arg)])
        x = np.linalg.qr(x)[0]

    def op(a):
        z = inv[:, None] * a
        return z - x @ (x.T @ z)

    return op, op(d.frac.to_numpy()[:, None])[:, 0]


def dips(d, key):
    p, e, _ = CLOCK[key]
    other = CLOCK["b" if key == "c" else "c"]
    d = d[abs(phase(d.t, *other[:2])) > other[2] / 2 + 0.35]
    op, y = project(d)
    t = d.t.to_numpy()
    z = -shape(t, CLOCK[key])
    x = op(z[:, None])[:, 0]
    coeff = x / (x @ x)
    depth = y @ coeff
    group = np.unique(np.floor(t + 0.5), return_inverse=True)[1]
    uncertainty = max(
        np.linalg.norm(np.bincount(group, weights=coeff * (y - x * depth))),
        np.linalg.norm(coeff),
    )
    hits = z < 0
    return {
        "clock": key,
        "n": len(d),
        "hits": sum(hits),
        "events": len(np.unique(np.rint((t[hits] - e) / p))),
        "depth_ppm": depth * 1e6,
        "night_ppm": uncertainty * 1e6,
        "injected_change_ppm": 1e6
        * (coeff @ op((d.frac.to_numpy() + 0.00055 * z)[:, None])[:, 0] - depth),
    }


def rotation(d, lunar=False):
    for p, e, h in CLOCK.values():
        d = d[abs(phase(d.t, p, e)) > h / 2 + 0.35]
    t = d.t.to_numpy()
    op, y = project(d, lunar)
    frequencies = np.r_[
        1 / P, 1 / (4 * P), np.arange(1 / 60, 1 / 20, 1 / (np.ptp(t) * 4))
    ]
    group = np.unique(np.floor(t / 10), return_inverse=True)[1]
    nb = group.max() + 1
    # Unit columns for the 2D projection at each frequency, after offsets.
    parts = []
    for chunk in np.array_split(frequencies, 16):
        angle = 2 * np.pi * (t[:, None] - E) * chunk
        a, b = op(np.sin(angle)), op(np.cos(angle))
        a /= np.linalg.norm(a, axis=0)
        b -= a * np.sum(a * b, axis=0)
        b /= np.linalg.norm(b, axis=0)
        parts.append(
            np.stack(
                [
                    np.array(
                        [
                            np.bincount(group, weights=y * col, minlength=nb)
                            for col in m.T
                        ]
                    )
                    for m in (a, b)
                ]
            )
        )
    influence = np.concatenate(parts, axis=1)
    rng = np.random.default_rng(669)
    boot = rng.choice([-1.0, 1.0], size=(nb, 4000))
    scores = np.sum(influence.sum(axis=2) ** 2, axis=0)
    null = sum((m @ boot) ** 2 for m in influence)
    best = scores[2:].argmax() + 2
    result = []
    for label, j in [("candidate", 0), ("four_periods", 1), ("rotation_scan", best)]:
        x = 2 * np.pi * (t - E) * frequencies[j]
        wave = np.column_stack([np.sin(x), np.cos(x)])
        matrix = op(wave)
        coeff = np.linalg.pinv(matrix)
        beta = coeff @ y
        errors = coeff * (y - matrix @ beta)
        contrib = np.array([np.bincount(group, weights=row) for row in errors])
        se = np.linalg.norm(contrib, axis=1)
        level = 0.002
        inj = coeff @ op((d.frac.to_numpy() + level * wave[:, 0])[:, None])[:, 0]
        ref = null[j] if j < 2 else null[2:].max(axis=0)
        result.append(
            {
                "test": label,
                "N": len(t),
                "blocks": nb,
                "period": 1 / frequencies[j],
                "amplitude_ppm": 1.0e6 * np.linalg.norm(beta),
                "max_axis_error_ppm": 1.0e6 * max(se),
                "tail": (1 + np.sum(ref >= scores[j])) / (1 + len(ref)),
                "injected_change_ppm": 1.0e6 * (inj[0] - beta[0]),
            }
        )
    return result


def run():
    light = []
    spin = []
    for star, cut in [
        (58167571, 1559),
        (58167571, 8063),
        (58167567, 1559),
        (58167570, 1559),
    ]:
        d = data(star, cut)
        for key in ("b", "c"):
            light.append(dict(star=star, cut=cut, **dips(d, key)))
        for lunar in [False, True] if star == 58167571 else [False]:
            for row in rotation(d, lunar):
                spin.append(dict(star=star, cut=cut, lunar=lunar, **row))
    for label, rows in [("ground", light), ("rotation", spin)]:
        frame = pd.DataFrame(rows)
        print(frame.round(4).to_string(index=False))
        frame.to_csv("toi669_" + label + ".csv", index=False, float_format="%.10g")


if __name__ == "__main__":
    run()
