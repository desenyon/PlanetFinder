"""Offline regression and consistency checks after cycles 1 and 2."""

from pathlib import Path
import numpy as np
import pandas as pd
from atmosphere import mask
from template_velocity import BANDS


def verify():
    # Positive barycentric correction moves the atmospheric line to longer
    # wavelengths, and all visits use the union of their exclusion intervals.
    c = 299792.458
    velocity = np.arange(-55.0, 56.0)
    w = 5000 * (1 + velocity / c)
    lines = np.array([[5000.0], [2e-25]])
    covered = mask(w, np.array([30.0, -20.0]), lines, np.empty((2, 0)), 1e-25)
    assert covered[velocity == 30].item() and covered[velocity == -20].item()
    assert not covered[velocity == 0].item() and not covered[velocity == -30].item()
    reference = Path(__file__).resolve().parents[1] / "measurements"
    for stem in (
        "spectral_fits",
        "spectral_colors",
        "spectral_nights",
        "spectral_activity",
        "spectral_checks",
        "atmosphere_fits",
        "atmosphere_checks",
        "cheops_epochs",
    ):
        file = stem + ".csv"
        pd.testing.assert_frame_equal(
            pd.read_csv(file), pd.read_csv(reference / file), atol=1e-5, rtol=1e-4
        )
    trial = pd.read_csv("atmosphere_fits.csv")
    for band in BANDS:
        group = trial[trial.band == band].set_index("mask")
        assert (
            0
            < group.at["standard", "masked_fraction"]
            < group.at["strict", "masked_fraction"]
            < 1
        )
        original = pd.read_csv("spectral_fits.csv").set_index("sample")
        np.testing.assert_allclose(
            group.at["original", "joint_K"],
            original.at[band + "+HIRES", "K"],
            atol=1e-5,
        )
    print("Cycle 1 and 2 checks passed")


if __name__ == "__main__":
    verify()
