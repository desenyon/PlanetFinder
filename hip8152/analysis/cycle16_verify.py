"""Reproduce the checks and inject into flux before selecting references."""

from pathlib import Path

import numpy as np
import pandas as pd
from legacy_epochs import shape

from gaia_field import crossings, prepare
from gaia_field_fetch import HOST, STARS
from gaia_field_test import analyze


def verify():
    base = Path(__file__).resolve().parents[1] / "measurements"
    obs, v = crossings()
    data = prepare(obs, v)
    assert not set(data[data.role == "reference"].source_id) & set(STARS)
    assert data.groupby("source_id").role.nunique().max() == 1
    assert v.groupby("group").split.nunique().max() == 1
    assert (v.loc[v.inside, "split"] == "candidate").all()
    assert v.inside.sum() == 2 and v.loc[v.inside, "gate"].nunique() == 2
    assert (v.n > 1).sum() == 3 and (v.loc[v.inside, "n"] == 1).all()
    original = analyze(obs, v)
    for name, table in original.items():
        for path in [base / (name + ".csv"), Path(name + ".csv")]:
            pd.testing.assert_frame_equal(
                table, pd.read_csv(path), check_dtype=False, rtol=1e-5, atol=1e-5
            )
    fits = original["gaia_field_fits"]
    primary = fits[(fits.tic == STARS[HOST]) & fits.primary]
    assert primary["mode"].tolist() == ["uncorrected"]
    assert primary.err_ppm.iloc[0] > 850 and primary["tail"].iloc[0] > 0.1
    # Injection prior to any quality-independent normalization/field selection.
    trial = obs.copy()
    mask = trial.source_id.isin(STARS)
    rows = trial[mask]
    baseline = data[data.role == "target"].groupby("source_id").base.first()
    trial.loc[mask, "flux"] -= (
        187e-6
        * rows.source_id.map(baseline).to_numpy()
        * shape(v.loc[rows.visit, "dt"].to_numpy())
    )
    other = analyze(trial, v)
    pd.testing.assert_frame_equal(original["gaia_holdout"], other["gaia_holdout"])
    np.testing.assert_allclose(
        other["gaia_field_fits"].depth_ppm - fits.depth_ppm, 187, atol=1e-6
    )
    print(
        "Verified the Gaia field separation, visit grouping, held-out tests, pipeline injections and summary tables."
    )


if __name__ == "__main__":
    verify()
