"""Check the KOA visit match, independent templates, simulated line depth and summary outputs."""

from pathlib import Path

import numpy as np
import pandas as pd
from hires_fetch import raw, visits
from hires_lines import INJECT, estimate, normalized, orders


def verify():
    d = visits()
    y = d[d.hit]
    assert len(d) == 85 and len(y) == 3 and y.available.all()
    assert (
        y.epoch.tolist() == [57, 126, 188]
        and not y.other.any()
        and d.control.sum() == 81
    )
    assert d.loc[d.hit, "year"].is_unique
    assert not (d.hit & d.control).any()
    assert len(list(raw.glob("HI.*_1_Flux.fits.gz"))) >= d.available.sum()
    # Test the direction and amplitude of line deepening on identical pixels,
    # independent of the fitted response from target vs reference observations.
    sample = orders(d.iloc[11])[4418]
    ref = normalized(sample)
    initial = estimate(sample, ref)
    deepened = estimate(sample, ref, INJECT)
    assert abs(initial[0]) < 1e-8 and abs(initial[2]) < 1e-6
    np.testing.assert_allclose(deepened[0] - initial[0], INJECT, rtol=0.025)
    base = Path(__file__).resolve().parents[1] / "measurements"
    for file in ["hires_contrast.csv", "hires_windows.csv"]:
        pd.testing.assert_frame_equal(
            pd.read_csv(file), pd.read_csv(base / file), rtol=1e-5, atol=1e-6
        )
    windows = pd.read_csv("hires_windows.csv")
    stats = pd.read_csv("hires_contrast.csv")
    assert (
        len(windows) == 6
        and len(stats) == 6
        and not set(windows.reference) & set(windows.koaid)
    )
    for name, subset in windows.groupby("reference"):
        assert set(subset.koaid) == set(y.koaid)
        for row in stats[stats.reference == name].itertuples():
            delta = subset[row.case + "_ppm"]
            assert row.triples == subset.controls.prod()
            np.testing.assert_allclose(delta.mean(), row.contrast_ppm, rtol=1e-5)
            assert (delta > 0).sum() == row.positive
    print("Cycle 12 checks passed")


if __name__ == "__main__":
    verify()
