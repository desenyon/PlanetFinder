"""Check geometry against an analytic overlap and an independent transit library."""

import numpy as np
import pandas as pd
from batman import _quadratic_ld
from legacy_survey import BASE
from toi707_eclipse import disk
from toi707_inputs import CLOCK


def check_geometry():
    for k in [0.017, 0.0235, 0.3, 1.0, 1.5, 8.0]:
        x, y = disk(k, (0.0, 0.0))
        t = np.linspace(0.01, 1 + k - 0.01, 400)
        # Uniform-brightness intersection of two circles in units of pi R^2.
        a = np.arccos(np.clip((t * t + 1 - k * k) / (2 * t), -1, 1))
        b = np.arccos(np.clip((t * t + k * k - 1) / (2 * t * k), -1, 1))
        area = (a + k * k * b - t * np.sin(a)) / np.pi
        np.testing.assert_allclose(np.interp(t, x, y), area, rtol=0, atol=2e-6)
        if k < 1:
            x, y = disk(k, (0.4, 0.2))
            exact = 1 - _quadratic_ld._quadratic_ld(t, k, 0.4, 0.2, 1)
            np.testing.assert_allclose(np.interp(t, x, y), exact, rtol=0, atol=1e-6)
        assert np.max(np.diff(y)) < 1e-7
        assert abs(y[-1]) < 1e-12


def run():
    check_geometry()
    out = {}
    for key in [
        "eclipse",
        "parity",
        "wings",
        "chiron_visits",
        "chiron_orders",
        "chiron_delta",
        "chiron_power",
    ]:
        file = f"toi707_{key}.csv"
        d = out[key] = pd.read_csv(file)
        pd.testing.assert_frame_equal(
            d, pd.read_csv(BASE / file), rtol=1e-6, atol=0.0001
        )
    v = out["chiron_visits"]
    assert len(v) == 4 and v.key.is_unique
    for row in out["chiron_power"].itertuples():
        p, e, _ = CLOCK[row.body]
        z = -np.sin(2 * np.pi * (v.btjd.to_numpy() - e) / p)
        np.testing.assert_allclose(
            row.projection, z[2:].mean() - z[:2].mean(), atol=1e-7
        )
    orders = out["chiron_orders"]
    assert abs(orders.inject_500 - 500).max() < 5
    d = orders.query("band!='oxygen' and first<2 and second>=2")
    night = d.groupby("order").bary.mean()
    assert len(night) == 34
    np.testing.assert_allclose(
        night.median(), out["chiron_delta"].query("band=='stellar'").delta_ms.item()
    )
    w = out["wings"]
    assert w.inside.eq(15).all() and (w.error > w.photon_floor_ppm).all()
    np.testing.assert_allclose(w.negative_ppm, -185.0)
    np.testing.assert_allclose(w.injected_ppm, 185.0)
    e = out["eclipse"]
    b = e.query("body=='b'").iloc[0]
    assert 0.02 < b.radius_ratio < 0.03 and abs(b.duration_h - CLOCK["b"][2]) < 0.2
    for tag, group in e[e.body == "candidate"].groupby("baseline"):
        host = group[group.model == "host"].iloc[0]
        np.testing.assert_allclose(host.gain - group.gain, group.host_gain, atol=1e-6)
        assert group.events.eq(27).all() and 0.014 < host.radius_ratio < 0.021
        assert group[group.model.str.endswith("_equal")].leave_min.min() > 0
        assert group[group.model.str.endswith("_larger")].separation_sigma.min() < 2
    a = out["parity"].query("flux=='PDCSAP'").set_index("test")
    assert a.n.to_dict() == {"even": 12, "odd": 15, "secondary": 26}
    assert abs(a.loc["secondary", "snr"]) < 1
    print(
        "Verified finite-disk integrals, known b, parity, edge sensitivity and two-night velocities."
    )


if __name__ == "__main__":
    run()
