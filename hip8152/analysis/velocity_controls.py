"""Velocity activity controls and alias projections for HIP 8152."""

import numpy as np
import pandas as pd

from epoch_overlap import DAVE
from rv import fit, orbits
from stellar import clocks, project, samples


def control(d, cols, extra):
    t = d.BJD.to_numpy() - 2457000
    wave = dict(clocks(t))
    x = []
    for col in cols:
        a = d[col]
        x.append(((a - a.mean()) / a.std()).fillna(0).to_numpy())
    for k in extra:
        if k in ("b", "c"):
            x.append(wave[k][:, 1])
        elif k == "DAVE":
            a = 2 * np.pi * t / DAVE
            x.extend([np.sin(a), np.cos(a)])
        else:
            x.extend(wave[k].T)
    return np.column_stack(x) if x else None


def fit_controls(d, reduction):
    proxy = ["SHK", "ha", "sodium"]
    matched = d[(d.Inst == "ESPRESSO") | d.SHK.notna()]
    assert len(matched) == 119
    models = [
        ("baseline", d, [], []),
        ("matched", matched, [], []),
        ("activity", matched, proxy, []),
        ("activity_impute", d, proxy, []),
        ("narrow", matched, ["SHK", "narrow", "sodium"], []),
        ("activity_berv", matched, proxy + ["BERV"], []),
        ("activity_berv_impute", d, proxy + ["BERV"], []),
        ("activity_berv_width_bis", matched, proxy + ["BERV", "bis", "fwhm"], []),
        ("activity_berv_bc", matched, proxy + ["BERV"], ["b", "c", "b_half", "c_half"]),
        ("activity_berv_d_half", matched, proxy + ["BERV"], ["d_half"]),
        ("activity_berv_DAVE", matched, proxy + ["BERV"], ["DAVE"]),
        (
            "activity_berv_no2021",
            matched[(matched.Inst != "ESPRESSO") | (matched.BJD > 2459580.5)],
            proxy + ["BERV"],
            [],
        ),
    ]
    for name, a, cols, extra in models:
        z = control(a, cols, extra)
        b, se, _, _ = fit(a, output=False, covariate=z)
        yield {
            "reduction": reduction,
            "model": name,
            "n": len(a),
            "b": b[-3],
            "c": b[-2],
            "K": b[-1],
            "error": se[-1],
            "sigma": b[-1] / se[-1],
        }


def aliases(d, label):
    t = d.BJD.to_numpy() - 2457000
    Z = pd.get_dummies(d.Inst, dtype=float).to_numpy()
    # Correlation of the fixed d signal with the best arbitrary phase at each
    # alternative frequency after projecting out group offsets and optional BERV.
    for adjust in [False, True] if "ESPRESSO" in d.Inst.values else [False]:
        if adjust:
            Z = np.column_stack([Z, (d.BERV - d.BERV.mean()).fillna(0)])
        wave = dict(clocks(t))
        target = project(Z, wave["d"][:, 0])
        target /= np.linalg.norm(target)
        f = 1 / orbits[-1][0]
        for k, p in [
            ("DAVE", DAVE),
            ("year_minus", 1 / (f - 1 / 365.25)),
            ("year_plus", 1 / (f + 1 / 365.25)),
            ("day_minus", 1 / (1 - f)),
            ("day_plus", 1 / (1 + f)),
        ]:
            a = 2 * np.pi * t / p
            wave[k] = np.column_stack([-np.sin(a), np.cos(a)])
        for k, X in wave.items():
            if k == "d":
                continue
            Q = np.linalg.qr(project(Z, X))[0]
            r = np.linalg.norm(target @ Q)
            yield {
                "sample": label,
                "berv": adjust,
                "clock": k,
                "window_r": r,
                "variance_share": r * r,
            }


def run():
    hi, esp, temp = samples()
    rows = []
    for label in ["ESO", "template"]:
        v = esp.copy()
        if label == "template":
            v[["RVel", "e_RVel"]] = temp[["RVel", "e_RVel"]]
        d = pd.concat([hi, v], ignore_index=True)
        rows.extend(fit_controls(d, label))
    out = pd.DataFrame(rows)
    print(out.round(4).to_string(index=False))
    out.to_csv("velocity_controls.csv", index=False, float_format="%.7g")
    a = pd.DataFrame(
        [
            r
            for sample, v in [("HIRES", hi), ("ESPRESSO", esp), ("joint", d)]
            for r in aliases(v, sample)
        ]
    )
    print(
        a.pivot(index="clock", columns=["sample", "berv"], values="window_r").round(3)
    )
    a.to_csv("velocity_aliases.csv", index=False, float_format="%.7g")


if __name__ == "__main__":
    run()
