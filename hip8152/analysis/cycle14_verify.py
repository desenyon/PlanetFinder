"""Check a known Doppler shift, drift sign, ephemeris and FEROS regressions."""

from pathlib import Path

import numpy as np
import pandas as pd

from feros import C, chunk, reference, scan
from feros_fetch import REFERENCES
from shared_orders import lamps


def verify():
    ref = reference(REFERENCES[0])
    x = C * np.log(np.arange(5050, 5080, 0.04))
    for step in [0.0, -100.0, 100.0, -0.322876]:
        y = ref(x - step) * (1 + 0.03 * (x - x.mean()) / np.ptp(x)) + 0.05
        np.testing.assert_allclose(chunk(x, y, ref)[0], step, atol=0.001)
    centers = np.arange(500, 3650, 250)

    def spikes(offset):
        return np.sum(
            [
                5000 * np.exp(-0.5 * ((np.arange(4096) - i - offset) / 1.15) ** 2)
                for i in centers
            ],
            axis=0,
        )

    lines = lamps(spikes(0), spikes(-0.25), np.arange(4096) * 2000.0)
    assert len(lines) == len(centers)
    np.testing.assert_allclose(np.array(lines)[:, 1], -500, atol=0.01)
    # The broad correlation must also recover a large velocity shift.
    grid = np.arange(C * np.log(4190), C * np.log(5710), 1500.0)
    assert scan((grid, ref(grid - 31000)), ref)[0] == 31000
    d = pd.read_csv("feros_visits.csv")
    assert len(d) == 2 and d.progenitor.is_unique and d.btjd.is_monotonic_increasing
    np.testing.assert_allclose(d.phase_hr, [-54.37956, -5.51348], atol=0.0001)
    expected = -0.802719 * np.sin(2 * np.pi * d.phase_hr / (24 * 5.839272260605495))
    np.testing.assert_allclose(expected, d.d, atol=1e-7)
    assert d.peak_corr.iloc[0] > 0.85 and d.peak_corr.iloc[1] < 0.06
    assert d.rms_A.iloc[1] > 4 * d.rms_A.iloc[0]
    assert abs(d.change_mps.diff().iloc[1]) > abs(np.diff(expected)[0])
    v = pd.read_csv("feros_pair.csv")
    assert len(v) == 9 and v.optimistic_snr.max() < 0.02
    assert v.native_corr2.min() > 0.45 and v.native_corr1.min() > 0.55
    assert (
        abs(v.rebinned_lamp_mps) < abs(v.rebinned_lamp_mps - np.diff(d.header_mps)[0])
    ).all()
    np.testing.assert_allclose(
        v.corrected_mps, v.uncorrected_mps - v.lamp_mps, atol=1e-5
    )
    np.testing.assert_allclose(v.predicted_d_mps, np.diff(expected)[0], atol=1e-7)
    np.testing.assert_allclose(v.minus100, -100, atol=6)
    np.testing.assert_allclose(v.plus100, 100, atol=6)
    base = Path(__file__).resolve().parents[1] / "measurements"
    for f in ["feros_visits.csv", "feros_pair.csv"]:
        pd.testing.assert_frame_equal(
            pd.read_csv(f), pd.read_csv(base / f), rtol=1e-5, atol=1e-6
        )
    print(
        "Verified FEROS timing, frames, native drift, Doppler injections, paired velocities and saved results."
    )


if __name__ == "__main__":
    verify()
