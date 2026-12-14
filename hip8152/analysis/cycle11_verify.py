"""Check cross-star independence, sign and normalization and Keck sampling summaries."""

from pathlib import Path

import numpy as np
import pandas as pd
from keck_reference import center, load, orbits, projection, validate


def verify():
    target, panel = load()
    assert "HIP8152" not in panel and panel.shape[1] == 85
    t = target.BJD.to_numpy() - 2457000
    orbits_fixed = np.column_stack(
        [-np.sin(2 * np.pi * (t - e) / p) for p, e in orbits]
    )
    op = projection(target, np.linspace(0.5, 1.5, len(t)))
    np.testing.assert_allclose(
        op @ (37 + orbits_fixed @ [2.4, 2.3, 0.803]), 0.803, atol=1e-9
    )
    # The baseline for any date must ignore that date.
    samples = np.arange(31)[:, None] + np.arange(12)[None, :] * 15
    toy = pd.DataFrame(samples.astype(float))
    x = center(toy, 30)
    toy.iloc[3] += 2.0
    y = center(toy, 30)
    np.testing.assert_allclose((y - x).iloc[3], 2.0)
    # A real shared shift should improve held-out stars under subtraction.
    rng = np.random.default_rng(8152)
    sample = pd.DataFrame(rng.normal(size=(130, 20)) + rng.normal(size=(130, 1)) * 1.4)
    assert validate(center(sample, 10), 10)["passes"]
    base = Path(__file__).resolve().parents[1] / "measurements"
    results = {}
    for kind in ["stars", "fit", "sampling", "overlap"]:
        file = "keck_reference_" + kind + ".csv"
        results[kind] = pd.read_csv(file)
        pd.testing.assert_frame_equal(
            results[kind], pd.read_csv(base / file), rtol=1e-4, atol=2e-5
        )
    split = results["sampling"]
    assert split.visits.sum() == 94 and not results["stars"].passes.any()
    np.testing.assert_allclose(split.information_fraction.sum(), 1)
    np.testing.assert_allclose(
        split.contribution_ms.sum(),
        pd.read_csv(base / "rv_summary.csv").K.iloc[0],
        atol=1e-5,
    )
    fits = results["fit"]
    np.testing.assert_allclose(
        fits.original_ms - fits.reference_ms, fits.corrected_fixed_weight_ms
    )
    assert (results["overlap"].n == 29).all()
    print("Cycle 11 checks passed")


if __name__ == "__main__":
    verify()
