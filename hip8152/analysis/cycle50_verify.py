"""Test the independent template census, cross responses and the cycle 43 reference."""

import numpy as np
import pandas as pd
from nirc2_gaia import BASE


def verify():
    q = pd.read_csv("cool50_validation.csv").set_index("label")
    assert len(q) == 11 and q.velocity_pass.all() and q.accepted.sum() == 10
    assert (
        q.loc["GJ 667 C", "target_j2000_as"] > 30
        and q.loc["GJ 667 C", "alternative_as"] < 1
    )
    assert (
        q.loc["GJ 887", "target_j2000_as"] < 1
        and q.loc["GJ 887", "alternative_as"] > 5000
    )
    assert q.loc["GJ 887", "gj887_correlation"] > 0.97
    d = pd.read_csv("cool50_response.csv")
    assert len(d) == 288 and d.included.sum() == 264
    assert set(d[d.included].label) == {"original", *q.index[q.accepted]}
    assert not d.duplicated(["label", "sign", "region", "offset"]).any()
    assert set(d.sign) == {1, -1} and set(d.offset) == {0, 2.5}
    np.testing.assert_allclose(
        d.groupby(["label", "offset", "sign"]).omitted_share.sum(), 1, atol=2e-8
    )
    np.testing.assert_allclose(
        (d.minimum_ppm - d.light_ppm) / d.error_ppm, d.difference_sigma, rtol=1e-7
    )
    old = pd.read_csv(BASE / "sky43_stress.csv")
    keys = ["sign", "region", "offset"]
    prev = old[
        (old.rotation == 10) & (old.model == "atmosphere") & (old.cut == "whole")
    ]
    original = d[d.label == "original"]
    check = original.merge(prev, on=keys, validate="one_to_one", suffixes=("", "_old"))
    assert len(check) == 24
    for a, b in [
        ("light_ppm", "light_ppm_old"),
        ("error_ppm", "scale_ppm"),
        ("gain", "gain_old"),
        ("original_response", None),
    ]:
        np.testing.assert_allclose(check[a], check[b] if b else 1, rtol=2e-6, atol=1e-7)
    # Reconstruct the single-order measurements from the total and each omission.
    singles = original[original.region != "all"].copy()
    singles["mid"] = singles.region.str.removeprefix("omit")
    singles = singles.merge(
        original[original.region == "all"], on=["sign", "offset"], suffixes=("", "_all")
    )
    restored = (
        singles.light_ppm_all - (1 - singles.omitted_share) * singles.light_ppm
    ) / singles.omitted_share
    prev = prev.set_index(keys)
    direct = [
        prev.loc[(r.sign, r.mid, r.offset), "light_ppm"] for r in singles.itertuples()
    ]
    np.testing.assert_allclose(restored, direct, atol=0.001)
    for k in ["validation", "response"]:
        name = "cool50_" + k + ".csv"
        pd.testing.assert_frame_equal(
            pd.read_csv(name), pd.read_csv(BASE / name), atol=1e-5, rtol=1e-6
        )
    print(
        "Verified identifications, both directions, 24 original fits, 20 regional reconstructions and matched injections."
    )


if __name__ == "__main__":
    verify()
