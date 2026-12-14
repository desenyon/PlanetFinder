"""Test fixed source positions with time-separated noise controls in TESS pixels."""

import numpy as np
import pandas as pd
from prf import register
from local import frames, score, detrend, phase, hip

# These positions were selected in earlier runs on the same images.
locations = np.array([(0, 0), (4, 2), (-4, -24), (6, 0)])
count_trials = 10000
# One arcsecond sampling within 12 arcseconds, then 3 arcseconds out to 60.
grid = np.unique(np.r_[np.arange(-60, 61, 3), np.arange(-12, 13)])
coords = np.array([(x, y) for x in grid for y in grid])
all_locations = np.vstack([locations, coords])


def parts(data, name):
    s, t, z, err, aux, A, _ = data
    h = hip[name][2]
    width = max(5.0, 2 * h)
    ok = np.ones(len(t), bool)
    for p, e, dur in hip.values():
        ok &= abs(phase(t, p, e)) > 0.75 * dur + 0.75
    events = list(score(data, name))
    flux, profiles = register(data, all_locations)
    floor = np.median(err[::9], axis=0).ravel()
    weights = np.array([np.median(floor / r[3].ravel()) for r in events])
    obs = sum(w * w * row[2].ravel() for w, row in zip(weights, events))
    cad = np.median(np.diff(t)) * 24
    # Train on one half of each sector. Withhold the other half, keeping entire
    # control windows on their own side of the split. Exclude the target windows.
    split = 0.5 * (t[0] + t[-1])
    control = [[], []]
    p, e, _ = hip[name]
    for mid in np.arange(t[0] + width / 24, t[-1] - width / 24, 3 / 24):
        if abs(mid - split) * 24 < width or abs(phase(mid, p, e)) < 2 * width:
            continue
        i, j = np.searchsorted(t, mid + np.array([-width, width]) / 24)
        m = ok[i:j]
        x = 24 * (t[i:j][m] - mid)
        edge = 0.65 * h + 0.15
        if (
            min(sum(x < -edge), sum(x > edge)) * cad < 1
            or sum(abs(x) < h / 2) * cad < 0.65 * h
        ):
            continue
        d, n = detrend(x, z[i:j][m], aux[i:j][m], h)
        control[int(mid > split)].append(d.ravel() * np.sqrt(n))
    return s, flux, profiles, weights, obs, floor, [np.stack(c) for c in control]


def trial(parts, train, depth, name, omit):
    ngrid = 2000
    info = 0
    injected = 0
    gridnoise = 0
    rng = np.random.default_rng(114313)
    observed = 0
    gram = 0
    noise = 0
    counts = []
    for s, flux, profiles, w, obs, floor, control in parts:
        if s == omit:
            continue
        a, b = control[train], control[1 - train]
        counts.append((len(a), len(b)))
        sc = np.maximum(
            floor, 1.4826 * np.median(abs(a - np.median(a, axis=0)), axis=0)
        )
        cov = 0.6 * np.cov(np.clip(a / sc, -6, 6), rowvar=False) + 0.4 * np.eye(len(sc))
        inv = np.linalg.inv(cov) / sc[None, :] / sc[:, None]
        inv -= np.outer(inv.sum(0), inv.sum(0)) / inv.sum()
        operator = flux * profiles @ inv
        observed += operator @ obs
        info += flux * np.sum(operator * profiles, axis=1) * np.sum(w**2)
        injected += flux * (operator @ profiles[0]) * np.sum(w**2) * depth * 1e-6
        gram += flux * (operator[:4] @ profiles[:4].T) * np.sum(w**2)
        # Each draw samples an off-event image for each observed event.
        draw = rng.integers(len(b), size=(count_trials, len(w)))
        samples = np.einsum("ijk,j->ik", b[draw], w)
        gridnoise += samples[:ngrid] @ operator.T
        noise += samples @ operator[:4].T
    denom = np.sqrt(np.diag(gram))
    actual = observed[:4] / denom
    score = observed / np.sqrt(info)
    winner = np.argmax(score)
    test = (gridnoise + injected) / np.sqrt(info)
    choice = np.argmax(test, axis=1)
    radii = np.linalg.norm(all_locations[choice], axis=1)
    gain = np.maximum(0, test.max(axis=1)) ** 2 - np.maximum(0, test[:, 0]) ** 2
    found = score[winner] ** 2 - score[0] ** 2
    east, north = all_locations[winner]
    scan = dict(
        clock=name,
        training_half=train + 1,
        omit=omit,
        east=east,
        north=north,
        distance=np.hypot(east, north),
        grid_gain=found,
        simulations=ngrid,
        as_large_gain=int(np.sum(gain >= found)),
        r68=np.percentile(radii, 68),
        r95=np.percentile(radii, 95),
    )
    rows = []
    for j, (east, north) in enumerate(locations[1:], 1):
        # Compare the best nonnegative common dip amplitude at both locations.
        def stat(z):
            pos = np.maximum(z, 0)
            return pos[..., j] ** 2 - pos[..., 0] ** 2

        diff = stat(actual)
        if_target = stat((noise + depth * 1e-6 * gram[:, 0]) / denom)
        if_offset = stat((noise + depth * 1e-6 * gram[:, j]) / denom)
        rows.append(
            dict(
                clock=name,
                training_half=train + 1,
                omit=omit,
                east=east,
                north=north,
                depth_ppm=depth,
                fit_center_ppm=observed[0] / gram[0, 0] * 1e6,
                fit_offset_ppm=observed[j] / gram[j, j] * 1e6,
                score_difference=diff,
                trials=count_trials,
                target_as_offset=int(np.sum(if_target >= diff)),
                offset_as_center=int(np.sum(if_offset <= diff)),
                min_controls=int(np.min(counts)),
            )
        )
    return rows, scan


if __name__ == "__main__":
    blocks = list(frames("hip"))
    rows = []
    scans = []
    for name, depth in [("short", 187.1), ("b", 430.0), ("c", 550.0)]:
        items = [parts(data, name) for data in blocks]
        print(name, [list(map(len, p[-1])) for p in items])
        for fold in (0, 1):
            for omit in (0, 3) if name == "short" else (0,):
                result, scan = trial(items, fold, depth, name, omit)
                rows.extend(result)
                scans.append(scan)
    scan = pd.DataFrame(scans)
    print(scan.round(3).to_string(index=False))
    scan.to_csv("positions.csv", index=False, float_format="%.6f")
    out = pd.DataFrame(rows)
    print(out.round(2).to_string(index=False))
    out.to_csv("location_trial.csv", index=False, float_format="%.6f")
