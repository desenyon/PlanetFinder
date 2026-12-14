"""Verify target/neighbor separation, injections and measured aperture signals."""

from pathlib import Path

import numpy as np
import pandas as pd

from neighbor_test import offsets, stars
from widefield import records


def verify():
    d = stars()
    field = d.iloc[:4]
    np.testing.assert_allclose(
        np.linalg.norm(offsets(field, 2019), axis=1), [0, 67, 81, 90], atol=1
    )
    assert {int(r[1]) for r in records("ticwide")} == set(field.ID.iloc[:3])
    assert {r[3] for r in records("gaiawide")} == set(field.GAIA.iloc[:3])
    g = pd.read_csv("neighbor_epochs.csv")
    assert g.records.tolist() == [66, 57, 63, 62]
    assert (g.inside == 2).all() and (g.core_3sigma == 1).all()
    assert (g.host_events_matched == 2).all() and g["tail"].min() > 0.01
    np.testing.assert_allclose(g.injection_ppm, 1e5)
    np.testing.assert_allclose(g.depth_ppm.iloc[0], 787.575, atol=0.1)
    a = pd.read_csv("neighbor_response.csv")
    assert (
        len(a) == 15
        and a.sector.nunique() == 5
        and (a.stress_ppm >= 2 * a.full_ppm - 1e-5).all()
    )
    p = pd.read_csv("neighbor_pixels.csv")
    both = p[p.sector == "all"].set_index("tic")
    assert (both.n == 20).all() and p.min_on_stamp.min() > 0.6
    assert p.min_shifted_ppm.min() > 130 and p.max_shifted_ppm.max() < 255
    np.testing.assert_allclose(p.injected_ppm, 187)
    assert (abs(both.loc[field.ID.iloc[1:], "depth_ppm"]) < 2).all()
    assert (
        abs(both.loc[164767175, "depth_ppm"] - 187)
        < both.loc[164767175, "sector_cluster_ppm"]
    )
    base = Path(__file__).resolve().parents[1] / "measurements"
    for f in [
        "widefield.csv",
        "neighbor_epochs.csv",
        "neighbor_response.csv",
        "neighbor_pixels.csv",
    ]:
        pd.testing.assert_frame_equal(
            pd.read_csv(f), pd.read_csv(base / f), rtol=1e-5, atol=1e-5
        )
    print(
        "Verified public catalog controls, Gaia transit matches, TESS aperture responses and pixel fits."
    )


if __name__ == "__main__":
    verify()
