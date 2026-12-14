"""Verify optical response, the EMMI clock and the field inventory independently."""

import numpy as np
import pandas as pd
from cycle46_verify import check_projection
from vista46_inputs import BASE
from vst47 import PPM


def run():
    check_projection()
    g = pd.read_csv("vst47_geometry.csv")
    assert g.file.is_unique and len(g) == 10
    assert g.selection.value_counts().to_dict() == {
        "edge": 1,
        "saturated": 3,
        "full": 3,
        "wings": 3,
    }
    assert (g.band.eq("u") == g.selection.eq("full")).all()
    assert g[g.band == "u"].peak.lt(17000).all()
    d = pd.read_csv("vst47_response.csv")
    assert set(d.file) == set(g[g.selection.isin(["full", "wings"])].file)
    assert d.groupby(["file", "model", "bound_px"]).size().eq(3).all()
    assert d.at_limit.sum() == 4 and d[d.at_limit].file.nunique() == 1
    assert set(d[d.at_limit].file) == set(d[d.bound_px > 1].file)
    assert not d[d.bound_px > 1].at_limit.any()
    assert (d.fraction < d.threshold).all()
    assert np.isfinite(d.select_dtypes("number")).all().all()
    for level in PPM:
        assert d[f"detected_{level}"].between(0, d.held).all()
        if level < 40000:
            assert not d[f"detected_{level}"].any()
    main = d[d.primary_mask & (d.bound_px < 1)]
    for track, x in main.groupby("model"):
        assert x.groupby("band").held.sum().to_dict() == {"i": 9, "u": 15, "z": 26}
        if track == "distant":
            np.testing.assert_allclose(
                x.set_index("file").sep_as, g.set_index("file").loc[x.file].distant_as
            )
        else:
            np.testing.assert_allclose(x.sep_as, 0.338368, atol=1e-6)
    e = pd.read_csv("emmi47_clock.csv")
    assert e.target_offset_as.lt(0.2).all() and e.program.nunique() == 1 and len(e) == 2
    span = np.diff(e.btjd).item()
    assert 23.7 < span * 1440 < 23.9
    # A free offset removes the mean. The largest difference over all phases
    # is K times the distance between the unit vectors at the two epochs.
    k = 0.934042885283
    angle = 2 * np.pi * (e.btjd.to_numpy() - 1336.045920192) / 28.98796579972
    vec = np.exp(1j * angle)
    change = -k * (vec[1] - vec[0])
    np.testing.assert_allclose(
        [e.delta_ms.iloc[1], e.max_delta_ms.iloc[1]],
        [change.imag, abs(change)],
        atol=2e-9,
    )
    for name in (
        "vst47_response",
        "vst47_geometry",
        "emmi47_clock",
        "emmi47_inventory",
    ):
        filename = name + ".csv"
        pd.testing.assert_frame_equal(
            pd.read_csv(filename), pd.read_csv(BASE / filename), rtol=1e-5, atol=1e-7
        )
    print(
        "Verified optical coverage, signed injections, centroid sensitivity and EMMI phase bounds."
    )


if __name__ == "__main__":
    run()
