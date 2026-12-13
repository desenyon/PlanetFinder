"""Recompute controls on data and test recovery on injected transit trains."""

import hashlib

import numpy as np
import pandas as pd

from khunt import R, curves, phase, search, targets
from kvets import events, kernel, refine, stack, stats


def replay():
    ids = set(targets().kepid)
    assert {int(p.stem) for p in (R / "peaks").glob("*.csv")} == ids
    assert {int(p.stem) for p in (R / "vet").glob("*.csv")} == ids
    count = 0
    seen = set()
    for p in sorted((R / "frozen").glob("*.csv")):
        assert (
            hashlib.sha256(p.read_bytes()).hexdigest()
            == p.with_suffix(".sha256").read_text().split()[0]
        )
        f = pd.read_csv(p)
        assert not seen.intersection(f.kic)
        seen.update(f.kic)
        g = pd.read_csv(R / f"hold-{p.stem}.csv").sort_values("Index")
        assert len(f) == len(g)
        assert np.allclose(
            f[["kic", "p", "e", "h"]], g[["kic", "p", "e", "h"]], atol=1e-10, rtol=0
        )
        for k, u in g.groupby("kic"):
            assert k in ids
            for hold in [False, True]:
                obs = curves(k, hold)
                assert all((q >= 14) == hold for q, t, y, s in obs)
                data = stack(obs)
                for r in u.itertuples():
                    v = stats(events(data, r.p, r.e, r.h))
                    saved = [
                        getattr(r, ("test_" if hold else "") + key)
                        for key in ["dep", "err", "snr"]
                    ]
                    assert np.allclose(
                        v, saved, atol=1e-4, rtol=1e-4, equal_nan=True
                    ), (k, v, saved)
                if hold:
                    count += len(u)
    print("targets", len(ids), "replayed", count, "on", len(seen), "stars", flush=True)


def recovery():
    rows = []
    for k, p, h in [
        (6278762, 0.812761, 1.1),
        (10187017, 2.85813, 1.5),
        (10130039, 6.57192, 2.3),
        (7673192, 17.91872, 3.4),
        (10130039, 43.89153, 4.6),
    ]:
        e = 132.05 + p * 0.293
        data = curves(k)
        info = sum(
            np.sum((kernel(phase(t, p, e) * 24, h) / s) ** 2) for q, t, y, s in data
        )
        dep = 16 / np.sqrt(info)
        obs = [
            (q, t, y - dep * kernel(phase(t, p, e) * 24, h), s) for q, t, y, s in data
        ]
        peaks = search(k, obs)
        matches = [r for r in peaks if abs(r[2] / p - 1) < h / 24 / 1000]
        assert len(matches) > 0, (k, p)
        _, _, pp, ee, hh, box, *_ = max(matches, key=lambda r: r[5])
        a = stack(obs)
        pp, ee, hh = refine(a, pp, ee, hh, dep)
        depth, err, snr = stats(events(a, pp, ee, hh))
        rows.append([k, p, pp, dep, depth, err, box, snr])
    f = pd.DataFrame(
        rows, columns="kic injected recovered dep fitted err box final".split()
    )
    print(f.round(5).to_string(index=False))
    f.to_csv(R / "injections.csv", index=False)


if __name__ == "__main__":
    replay()
    if R.name == "k4":
        recovery()
