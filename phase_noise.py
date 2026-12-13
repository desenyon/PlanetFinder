"""Compare with random phase shifts per sector. This is a diagnostic after selection."""

import numpy as np
import pandas as pd

from expand import R
from validation import catalog, depths, obs_for, quick


def shifts(tic, p, e, h, extra, cats, rng):
    obs = obs_for(tic, cats)
    obs += [o for o in quick(tic, cats) if o[0] not in {s for s, *_ in obs}]
    total = np.zeros((20001, 2))
    sectors = 0
    for o in obs:
        if not len(depths([o], p, e, h)):
            continue
        sectors += 1
        controls = []
        for shift in np.r_[0, rng.uniform(0.32, p - 0.32, 150)]:
            a = depths([o], p, e, h, shift)
            if len(a):
                weight = a[:, 4] ** -2
                controls.append([weight @ a[:, 3], weight.sum()])
        c = np.array(controls)
        total += c[np.r_[0, rng.integers(1, len(c), 20000)]]
    ratios = total[:, 0] / np.sqrt(total[:, 1])
    sample = ratios[1:]
    return [
        tic,
        extra,
        p,
        sectors,
        ratios[0],
        sample.std(),
        np.quantile(sample, 0.999),
        np.sum(sample >= ratios[0]),
        np.sum(-sample >= ratios[0]),
    ]


if __name__ == "__main__":
    rng = np.random.default_rng(131226)
    out = []
    for file in ["fits", "repeat"]:
        for r in pd.read_csv(R / f"{file}.csv").itertuples():
            if file == "fits" and r.tic not in (
                437259912,
                306990399,
                298070500,
                317597583,
            ):
                continue
            cats = catalog()
            if file == "repeat" and r.tic in (306990399, 286763141):
                b = pd.read_csv("data/alternate/all_signals_toi_hosts.csv.gz")
                b = b[(b.tic == r.tic) & (b["rank"] == 1)].iloc[0]
                cats[r.tic] = list(cats[r.tic]) + [
                    (b.period, b.t0 + 2457000, b.duration_h)
                ]
            out.append(shifts(r.tic, r.P, r.E, r.hours, file, cats, rng))
            print(out[-1], flush=True)
    pd.DataFrame(
        out,
        columns="tic search period sectors ratio noise_sd q999 deeper brighter".split(),
    ).to_csv(R / "noise.csv", index=False)
