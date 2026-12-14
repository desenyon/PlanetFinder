"""Independent detector and recovery checks on all archived and reprocessed power spectra."""

import numpy as np
import pandas as pd
from gem49_fringe import PPM, SCALE, consensus, ring, rotated
from gemini_fringe import GRID, X, Y, transform
from nirc2_gaia import BASE
from retrieve import raw


def verify():
    meta = pd.read_csv("gem49_epochs.csv")
    assert meta.file.is_unique and len(meta) == 42 and meta.frames.sum() == 42000
    assert (meta.groupby(["night", "seq"]).arm.nunique() == 2).all()
    target = meta[meta.star.isin(["124573851", "TOI669"])]
    assert len(target) == 20 and target.peak.max() < 65535
    assert set(target.band) == {"clear", "Blue-562", "Red-832"}
    for p in pd.concat([meta, pd.read_csv("gem49_standards.csv")]).file:
        with np.load((raw / p).with_suffix(".npz")) as d:
            a = d["split"]
            assert a.shape == (2, 256, 256) and np.isfinite(a).all() and a.min() >= 0
            if "ps" in d:
                np.testing.assert_allclose(d["ps"], a.mean(axis=0))
    scores = pd.read_csv("gem49_scores.csv")
    assert len(scores) == 36 and scores.stars.between(2, 4).all()
    assert scores.score.lt(scores.cutoff).all() and not scores.pass_both.any()
    np.testing.assert_allclose(
        scores.measured_as, np.hypot(scores.dx, scores.dy) * scores.scale_as
    )
    assert abs(scores.measured_as - scores.radius_as).max() <= 0.025
    r = pd.read_csv("gem49_recovery.csv")
    assert len(r) == 20 and r.trials.eq(36).all()
    for p in PPM:
        for mode in ("ideal", "half"):
            assert r[f"{mode}_{p}"].between(0, 36).all()
    assert (r.ideal_484 == 0).all()
    c = pd.read_csv("gem49_controls.csv")
    assert c.star.nunique() == 3 and c.pass_both.all() and c.error_px.max() <= 1
    assert not c.ceiling.any()
    # A noise-free binary in Fourier power produces two opposite peaks.
    z = 21 + 23j
    image = transform(
        2 * np.cos(2 * np.pi * (X * z.real + Y * z.imag) / 256), np.ones_like(X)
    )
    mask = ring(abs(z) * SCALE["r"], SCALE["r"])
    both = np.stack([image, image])
    assert GRID[mask][consensus(both)[mask].argmax()] == z
    assert image.max() >= rotated(both, mask).max()
    for key in ["epochs", "scores", "recovery", "controls", "standards"]:
        fn = f"gem49_{key}.csv"
        pd.testing.assert_frame_equal(
            pd.read_csv(fn), pd.read_csv(BASE / fn), rtol=1e-6, atol=1e-7
        )
    print(
        "Verified 55 cubes, three positive controls, symmetric geometry and recovery results."
    )


if __name__ == "__main__":
    verify()
