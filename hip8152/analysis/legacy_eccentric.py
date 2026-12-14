"""Can the much larger eccentric orbit at TOI-1736 account for the short-period match?"""

import hashlib
from io import StringIO

import numpy as np
import pandas as pd
from survey_inputs import VIZ, get, raw, read
from survey_test import columns

P, E = 1.01038699279, 1790.85072267
INNER = (7.073076, 1792.795)
GIANT = np.array([571.25, 1701.81, 0.3685, 2.8312])


def sophie():
    get({"sop1736": (VIZ, {"-source": "J/A+A/680/A84/toi1736", "-out.max": 5000})})
    lines = [
        z
        for z in (raw / "sop1736").read_text().splitlines()
        if z and not z.startswith("#")
    ]
    digest = hashlib.sha256("\n".join(sorted(lines)).encode()).hexdigest()
    assert digest == "a9098540e1506ba98586bdbe01dd7f806cfac515c4fd38db127b9dd98f0588cb"
    d = pd.read_csv(StringIO("\n".join(lines)), sep="\t", skiprows=[1, 2])
    assert (
        len(d) == 152 and d.ObsID.is_unique and d.BJD.is_unique and (d.e_RV > 0).all()
    )
    d["RVel"] = d.RV * 1000
    d["e_RVel"] = d.e_RV * 1000
    d["night"] = np.floor(d.BJD).astype(int)
    d["t"] = d.BJD - 2457000
    d["Inst"] = "SOPHIE"
    return d.sort_values("BJD")


def kepler(t, params, conjunction=True):
    p, e0, e, w = params
    nu = np.pi / 2 - w if conjunction else 0.0
    h = 2 * np.arctan2(np.sqrt(1 - e) * np.sin(nu / 2), np.sqrt(1 + e) * np.cos(nu / 2))
    m = h - e * np.sin(h) + 2 * np.pi * (t - e0) / p
    u = m.copy()
    for _ in range(10):
        u -= (u - e * np.sin(u) - m) / (1 - e * np.cos(u))
    assert np.max(abs(u - e * np.sin(u) - m)) < 1e-10
    f = np.arctan2(np.sqrt(1 - e**2) * np.sin(u), np.cos(u) - e)
    return np.cos(w + f) + e * np.cos(w)


def regress(t, y, err, inst, night, extras, balanced):
    controls = columns(t, inst, [])
    b = 2 * np.pi * (t - INNER[1]) / INNER[0]
    z = -np.sin(2 * np.pi * (t - E) / P)
    x = np.column_stack([controls, -np.sin(b), np.cos(b), *extras])
    weights = 1 / err
    if balanced:
        weights = 1 / np.sqrt(np.bincount(night)[night])
    else:
        for _ in range(3):
            r = (
                y
                - x @ np.linalg.lstsq(x * weights[:, None], y * weights, rcond=None)[0]
            )
            for j in np.unique(inst):
                use = inst == j
                scatter = 1.4826 * np.median(abs(r[use] - np.median(r[use])))
                weights[use] = (
                    err[use] ** 2 + max(0, scatter**2 - np.median(err[use] ** 2))
                ) ** -0.5
    model = np.column_stack([x, z])
    op = np.linalg.pinv(model * weights[:, None]) * weights
    beta = op @ y
    residual = y - model @ beta

    def uncertainty(index):
        return np.linalg.norm(
            np.bincount(night, weights=op[index] * residual)
        ) * np.sqrt(len(y) / (len(y) - model.shape[1]))

    np.testing.assert_allclose(op[-1] @ (y + z) - beta[-1], 1.0, atol=1e-6)
    j = controls.shape[1]
    return {
        "K_ms": beta[-1],
        "night_ms": uncertainty(-1),
        "b_ms": beta[j],
        "b_err": uncertainty(j),
        "giant_first_ms": beta[j + 2],
        "rms_ms": np.std(residual),
    }


def scan(d, label):
    t = d.t.to_numpy()
    inst = np.unique(d.Inst, return_inverse=True)[1]
    night = np.unique(d.night, return_inverse=True)[1]
    y = d.RVel.to_numpy()
    err = d.e_RVel.to_numpy()
    v = kepler(t, GIANT)
    deriv = []
    for step in np.diag([0.01, 0.01, 0.0001, 0.0001]):
        diff = kepler(t, GIANT + step) - kepler(t, GIANT - step)
        deriv.append(diff / np.std(diff))
    phase = (t - t.mean()) * 2 * np.pi / GIANT[0]
    models = {
        "circular": [np.cos(phase), np.sin(phase)],
        "periastron": [kepler(t, GIANT, False)],
        "conjunction": [v],
        "local": [v, *deriv],
        "five_harmonics": [f(k * phase) for k in range(1, 6) for f in (np.sin, np.cos)],
    }
    rows = []
    for name, extra in models.items():
        for balanced in [False, True]:
            result = regress(t, y, err, inst, night, extra, balanced)
            rows.append(
                dict(
                    series=label,
                    model=name,
                    balanced=balanced,
                    visits=len(d),
                    nights=len(np.unique(night)),
                    **result,
                )
            )
    return rows


def run():
    d = read()[1].query("TKS=='T001736'").sort_values("BJD")
    assert len(d) == 343
    rows = scan(d, "TKS") + scan(sophie(), "SOPHIE")
    for label, part in d.groupby("Inst"):
        rows.extend(scan(part, label))
    table = pd.DataFrame(rows)
    table.to_csv("legacy34_eccentric.csv", index=False, float_format="%.12g")
    print(
        table.query("series in ['TKS','SOPHIE'] or (model=='local' and balanced)")
        .round(3)
        .to_string(index=False)
    )


if __name__ == "__main__":
    run()
