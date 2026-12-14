"""Verify field estimates with a target-only injection before matching and baseline fits."""

from pathlib import Path

import numpy as np
import pandas as pd
from compare669 import CLOCK, HOST, STARS, heldout, observations, shape

BASE = Path(__file__).resolve().parents[1] / "measurements"


def run():
    out = {}
    for key in ["validation", "events", "estimate"]:
        f = f"compare669_{key}.csv"
        out[key] = pd.read_csv(f)
        pd.testing.assert_frame_equal(
            out[key], pd.read_csv(BASE / f), rtol=1.0e-6, atol=1.0e-5
        )
    obs, target = observations()
    sel = target[target.hit]
    group = sel.group.unique().item()
    test = heldout(obs, group)
    assert not test[test.check].source_id.isin(STARS.values()).any()
    z = shape(sel.t.to_numpy(), CLOCK["c"])
    assert len(z) == 2
    events = out["events"]
    fit = out["estimate"].set_index("control")
    for key in ["field", "uncorrected", "flag_only"]:
        pair = events.loc[events.control == key].sort_values("btjd")
        beta = np.linalg.lstsq(z[:, None], pair.corrected_ppm, rcond=None)[0].item()
        np.testing.assert_allclose(beta, fit.loc[key, "depth_ppm"])
    assert not fit.loc["row_only", "available"] and pd.isna(
        fit.loc["row_only", "depth_ppm"]
    )
    assert (
        fit.loc["field", "control_pairs"] == 19 and fit.loc["field", "rank_tail"] == 0.1
    )
    orig = pd.read_csv(BASE / "gaia669_light.csv").query("clock=='c' and band=='g'")
    np.testing.assert_allclose(
        orig.depth_ppm.item(), fit.loc["uncorrected", "depth_ppm"]
    )
    # Perturb only the two actual observations, then rebuild all comparison
    # stars and flux references for the event. The field must not move.
    for ppm in [484.0, -484.0]:
        altered = obs.copy()
        hit = (altered.source_id == HOST) & altered.hit
        altered.loc[hit, "flux"] *= 1 - ppm * z * 1e-6
        post = heldout(altered, group)
        np.testing.assert_allclose(test.field, post.field, equal_nan=True)
        ix = test.source_id == HOST
        diff = (post.loc[ix, "loss"] - test.loc[ix, "loss"]).to_numpy()
        np.testing.assert_allclose(
            diff @ z / (z @ z),
            np.sign(ppm) * fit.loc["field", "injection_ppm"],
            atol=1.0e-6,
        )
    print(
        "Verified duplicate handling, held-out reference stability, signed injections and depth."
    )


if __name__ == "__main__":
    run()
