"""Verify exposure identities, timing conventions, empirical ranks and sensitivity."""

import numpy as np
import pandas as pd
from gaia669 import HOST, MEASURE, field
from ground import phase
from toi669_inputs import E, P


def verify():
    a = field()
    d = a[a.source_id == HOST]
    assert len(d) == 59 and (np.diff(d.t) > 5 / 86400).all()
    times = phase(d.t, P, E)
    np.testing.assert_allclose(
        times[abs(times) < 1.445], [-0.733270, 1.043047], atol=0.00001
    )
    assert np.abs((E - 45 * P) - (2989.9040 - 196 * 9.52926)) * 24 < 0.25
    depth = pd.read_csv("gaia669_light.csv")
    g = depth.query("clock=='c' and band=='g'").iloc[0]
    assert (
        g.hits == 2
        and g.events == 1
        and g.pairs == 20
        and np.isclose(g.rank_tail, 2 / 21)
    )
    np.testing.assert_allclose(depth.injected_ppm, 484)
    pixels = pd.read_csv(MEASURE / "toi669_pixels.csv")
    other = pd.read_csv("gaia669_neighbors.csv")
    assert set(other.tic) == set(pixels.tic) - {124573851}
    assert other.hits.min() == 1 and other.hits.max() == 2
    assert (other.shifted_limit_pct < other.required_full_pct).all()
    assert (other.min_color_factor > 3).all()
    velocity = pd.read_csv("gaia669_velocity.csv").iloc[0]
    assert velocity.visits == 27 and np.isclose(velocity.injected_ms, 2.711)
    for key in ["neighbors", "light", "velocity"]:
        path = f"gaia669_{key}.csv"
        pd.testing.assert_frame_equal(
            pd.read_csv(path), pd.read_csv(MEASURE / path), rtol=1.0e-5, atol=1.0e-7
        )
    print(
        "Verified Gaia crossing times, controls, aperture comparisons, velocity injection and three tables."
    )


if __name__ == "__main__":
    verify()
