"""Wavelength-matched, date-held-out comparisons. Units for all deficits are ppm."""

import numpy as np
import pandas as pd
from spherex_image import DEPTH, extract


def match(row, controls):
    pool = controls[(controls.band == row.band) & (controls.date != row.date)]
    delta = pool.wave_um - row.wave_um
    use = pool[abs(delta) <= row.width_um]
    n = use.date.nunique()
    valid = n >= 3 and use.wave_um.min() < row.wave_um < use.wave_um.max()
    rec = {
        "obs_id": row.obs_id,
        "band": row.band,
        "epoch": row.epoch,
        "date": row.date,
        "wave_um": row.wave_um,
        "matched": len(use),
        "dates": n,
        "nearest_um": abs(delta).min(),
        "bracketed": valid,
        "formal_ppm": row.formal_ppm,
    }
    if valid:
        for method in ["psf", "ap"]:
            # Give each UTC date one vote. f_nu ~ wavelength^-2 is approximate.
            ref = (use[method] * use.wave_um**2).groupby(use.date).median().median()
            ratio = row.wave_um**2 / ref
            rec[method + "_ppm"] = 1e6 * (1 - getattr(row, method) * ratio)
            rec[method + "_inj_ppm"] = (
                1e6 * (getattr(row, method) - getattr(row, "sim_" + method)) * ratio
            )
    return rec


def compare(d):
    usable = d[d.clean & ~d.other & d.hit]
    controls = d[d.control]
    trials = pd.DataFrame(match(r, controls) for r in controls.itertuples())
    tests = pd.DataFrame(match(r, controls) for r in usable.itertuples())
    rows = []
    for method in ["psf", "ap"]:
        key = method + "_ppm"
        ctrl = trials[trials.bracketed]
        day = ctrl.groupby("date")[key].median()
        held = tests[tests.bracketed]
        for epoch, group in held.groupby("epoch"):
            deficit = group[key].median()
            rows.append(
                {
                    "epoch": epoch,
                    "method": method,
                    "frames": len(group),
                    "controls": len(ctrl),
                    "dates": len(day),
                    "deficit_ppm": deficit,
                    "control_median_ppm": day.median(),
                    "control_mad_ppm": 1.4826 * np.median(abs(day - day.median())),
                    "control_rms_ppm": np.sqrt((day**2).mean()),
                    "as_deep_dates": (day >= deficit).sum(),
                    "injected_ppm": 1e6 * DEPTH,
                    "median_change_ppm": group[method + "_inj_ppm"].median(),
                }
            )
    return tests, pd.DataFrame(rows)


def save(d):
    tests, summary = compare(d)
    for name, table in [
        ("windows", d[d.hit].iloc[:, :13]),
        ("matched", tests),
        ("sensitivity", summary),
    ]:
        print(table.round(5).to_string(index=False))
        table.to_csv("spherex_" + name + ".csv", index=False, float_format="%.9g")


if __name__ == "__main__":
    save(extract())
