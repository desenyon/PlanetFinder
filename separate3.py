"""Check the TOI-2457 timing ambiguity, excluding predicted overlaps in both directions."""

import numpy as np
import pandas as pd

from gather3 import R
from inspect2457 import unmask
from inspect_lc import phase
from sector110 import E, H, P
from survey import catalog
from validation import depths, quick, summary
from vet import fit


def clean(obs):
    out = []
    for s, t, y, sig in obs:
        m = abs(y) < 8 * sig
        if s == 110:
            # Reject extreme jumps in the full-frame photometry, including adjacent cadences.
            m = np.convolve((~m).astype(int), np.ones(7), mode="same") == 0
        out.append((s, t[m], y[m], sig))
    return out


def exclude(obs, p, e, h):
    out = []
    for s, t, y, sig in obs:
        m = abs(phase(t, p, e)) > h / 24
        out.append((s, t[m], y[m], sig))
    return out


def drop(obs, midpoints):
    out = []
    for s, t, y, sig in obs:
        m = np.ones(len(t), bool)
        for mid in midpoints:
            m &= abs(t - mid) > 0.25
        out.append((s, t[m], y[m], sig))
    return out


def summarize(obs, label, p, e, h):
    a = depths(obs, p, e, h)
    d, u = summary(a)
    shifts = np.array(
        [summary(depths(obs, p, e, h, z))[0] for z in np.linspace(0.23, p - 0.23, 200)]
    )
    sd = np.nanstd(shifts)
    print(label, len(a), np.round([d, u, sd, np.nanmax(shifts)], 1), flush=True)
    return [label, len(a), d, u, sd, np.nanmax(shifts)]


if __name__ == "__main__":
    obs = clean(unmask())
    seed = (4361.316 - 2175.255) / 154
    other = drop(obs, [4318.743, 2189.45])
    (p, e, h, d), cov = fit(other, seed, 2175.255, 2.56)
    print("overlaps", [(n, e + n * p, phase(e + n * p, P, E) * 1440) for n in [1, 151]])
    print("transits for outer")
    traces = []
    for s, t, y, sig in obs:
        for n in np.unique(np.rint((t - e) / p)):
            mid = e + n * p
            if t.min() - 0.1 < mid < t.max() + 0.1:
                k = abs(t - mid) < h / 48
                traces.append([s, n, mid, k.sum(), phase(mid, P, E) * 1440])
    events = pd.DataFrame(
        traces,
        columns="sector cycle mid_btjd in_cadences nearest_inner_minutes".split(),
    )
    events.to_csv(R / "2457_outer_coverage.csv", index=False)
    print(events.round(4).to_string(index=False))
    outer = depths(obs, p, e, h)
    print(outer.round(3))
    np.savez(R / "2457_outer.npz", p=p, e=e, h=h, d=d, cov=cov)
    # Conservative blind masks of all revised outer transits plus their immediate wings.
    corrected = exclude(obs, p, e, 3.5)
    records = []
    for label, sectors in [
        ("early", [32, 98, 106]),
        ("S109", [109]),
        ("S110", [110]),
        ("late", [109, 110]),
        ("all", [32, 98, 106, 109, 110]),
    ]:
        sub = [o for o in corrected if o[0] in sectors]
        records.append(summarize(sub, label, P, E, H))
    a = depths(corrected, P, E, H)
    pd.DataFrame(a, columns="sector cycle btjd ppm error".split()).to_csv(
        R / "2457_clean.csv", index=False
    )
    print(
        "odd even",
        summary(a[a[:, 1] % 2 == 0]),
        summary(a[a[:, 1] % 2 == 1]),
        "half",
        summary(depths(corrected, P, E, H, P / 2)),
    )
    pd.DataFrame(
        records, columns="subset n depth white_error control_sd control_max".split()
    ).to_csv(R / "2457_corrected.csv", index=False)
    print("TOI-5392 QLP extra")
    r = pd.read_csv(R / "held_240_300.csv").query("tic==198512478").iloc[0]
    a = depths(list(quick(198512478, catalog())), r.p, r.epoch, r.h)
    print(len(a), summary(a))
    pd.DataFrame(a, columns="sector cycle btjd ppm error".split()).to_csv(
        R / "5392_extra.csv", index=False
    )
