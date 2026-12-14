from pixel import *
import json


def detrend(x, z, aux, h):
    X = np.column_stack([np.ones(len(x)), x, aux - np.mean(aux, axis=0)])
    shape = np.clip(0.5 + (0.5 * h - abs(x)) / (0.16 * h), 0, 1)
    v = shape - X @ np.linalg.lstsq(X, shape, rcond=None)[0]
    return -np.tensordot(v, z, axes=(0, 0)) / (v @ v), v @ v


def sector(data, star, name, delta=3):
    phases = hip if star == "hip" else targets
    p, e, h = phases[name]
    s, t, z, err, aux, A, center = data
    ok = np.ones(len(t), bool)
    for other, (po, eo, ho) in phases.items():
        ok &= abs(phase(t, po, eo)) > 0.75 * ho + 0.75
    cad = np.median(np.diff(t)) * 24
    null = []
    width = max(5, 2 * h)
    for mid in np.arange(t.min(), t.max(), delta / 24):
        i, j = np.searchsorted(t, mid + np.array([-width, width]) / 24)
        m = ok[i:j]
        x = 24 * (t[i:j][m] - mid)
        if (
            min(sum(x < -(0.65 * h + 0.15)), sum(x > 0.65 * h + 0.15)) * cad < 1
            or sum(abs(x) < h / 2) * cad < 0.65 * h
        ):
            continue
        b, v = detrend(x, z[i:j][m], aux[i:j][m], h)
        null.append(b.ravel() * np.sqrt(v))
    rows = list(score(data, name, star))
    if not rows:
        return
    target = np.median(z[::5], axis=0)
    count = np.sum(target * rows[0][4]) / np.sum(rows[0][4] ** 2)
    grid = np.arange(-60, 61, 2)
    east, north = np.meshgrid(grid, grid)
    coords = np.stack([east.ravel(), north.ravel()])
    shifts = np.linalg.solve(A, coords).T
    prf = np.stack(
        [shift(rows[0][4], off[::-1], order=1, mode="constant") for off in shifts]
    ).reshape(len(shifts), -1)
    # Diagonal shrinkage plus the dominant correlated modes seen off transit.
    null = np.stack(null)
    std = np.median(abs(null - np.median(null, axis=0)), axis=0) * 1.4826
    floor = np.median(err[::9], axis=0).ravel()
    std = np.maximum(std, floor)
    scaled = np.clip(null / std, -6, 6)
    cov = 0.6 * np.cov(scaled, rowvar=False) + 0.4 * np.eye(len(std))
    W = np.linalg.inv(cov) / std[None, :] / std[:, None]
    W -= np.outer(W.sum(0), W.sum(0)) / W.sum()
    scores = prf @ W
    info = np.sum(scores * prf, axis=1)
    obs = np.array([r[2].ravel() for r in rows])
    coeff = np.array([np.median(floor / r[3].ravel()) for r in rows])
    return coords, count, s, info, scores, coeff, obs, null, prf


def measure(blocks, star, name, nboot=500):
    rng = np.random.default_rng(32)
    parts = [sector(b, star, name) for b in blocks]
    parts = [item for item in parts if item is not None]
    coords = parts[0][0]
    o = coords.shape[1] // 2
    scores = []
    weights = []
    sim = []
    sects = []
    for _, count, s, info, x, a, obs, null, prf in parts:
        U = np.sum(a**2)
        sc = count * x @ (obs.T @ (a**2))
        w = count**2 * info * U
        # Simulate equal-depth on-target sources at off-event positions in each sector.
        trial = null[rng.integers(len(null), size=(nboot, len(a)))]
        sim.append((count * x) @ (np.einsum("ijk,j->ik", trial, a)).T)
        scores.append(sc)
        weights.append(w)
        sects.append(s)
        print(
            "sector",
            s,
            "controls",
            len(null),
            "windows",
            len(a),
            "center",
            round(sc[o] / w[o] * 1e6),
            "+-",
            round(1e6 / np.sqrt(w[o])),
            "peak",
            coords[:, np.argmax(sc / np.sqrt(w))],
            flush=True,
        )
    w = np.sum(weights, axis=0)
    sc = sum(scores)
    dep = sc[o] / w[o]
    peak = np.argmax(sc / np.sqrt(w))
    print(
        "PEAK",
        star,
        name,
        coords[:, peak],
        "Z",
        round(sc[o] / np.sqrt(w[o]), 1),
        "depth",
        round(dep * 1e6, 1),
        flush=True,
    )
    sim = sum(sim)
    loc = coords[
        :,
        np.argmax(
            (
                sim
                + dep
                * np.sum(
                    [
                        ct**2 * (a @ a) * (x @ prf[o])
                        for _, ct, s, info, x, a, obs, null, prf in parts
                    ],
                    axis=0,
                )[:, None]
            )
            / np.sqrt(w[:, None]),
            axis=0,
        ),
    ]
    print("r68 r95", np.percentile(np.linalg.norm(loc, axis=0), [68, 95]), flush=True)
    rows = []
    for k in [-1, *range(len(parts))]:
        z = sc / np.sqrt(w) if k < 0 else (sc - scores[k]) / np.sqrt(w - weights[k])
        rows.append(
            [
                star,
                name,
                0 if k < 0 else sects[k],
                *coords[:, np.argmax(z)],
                z.max(),
                z[o],
            ]
        )
    np.savez(f"local_{star}{name}.npz", coords=coords, sc=sc, w=w, loc=loc)
    return rows


if __name__ == "__main__":
    results = []
    for star, names in [
        ("hip", ["short", "b", "c"]),
        ("5034", ["outer", "inner", "listed"]),
    ]:
        blocks = list(frames(star))
        for name in names:
            results += measure(blocks, star, name)
        del blocks
    pd.DataFrame(
        results, columns=["star", "name", "omit", "east", "north", "peak", "target"]
    ).to_csv("robust.csv", index=False)
