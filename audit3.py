"""Regression checks for the frozen training selections, observations and overlap."""

import hashlib
from pathlib import Path

import numpy as np
import pandas as pd

from gather3 import D, R
from validation import summary

plan = pd.read_csv(R / "plan.csv")
assert plan.tic.nunique() == 426 and len(plan[~plan.reserve]) == 2300
assert (plan.groupby("tic").reserve.sum() == 1).all()
assert (
    plan[plan.reserve].set_index("tic").s.sort_index() == plan.groupby("tic").s.max()
).all()
assert all(
    (D / f"{r.tic}-{r.s}.fits").exists() for r in plan[~plan.reserve].itertuples()
)
assert len(list((R / "fastpeaks").glob("*.csv"))) == 426
assert len(pd.read_csv(R / "measured.csv")) == 9835
held = []
for f in R.glob("frozen_*.csv"):
    assert (
        f.with_suffix(".sha256").read_text()
        == hashlib.sha256(f.read_bytes()).hexdigest()
    )
    df = pd.read_csv(f)
    other = pd.read_csv(R / f.name.replace("frozen", "held"))
    pd.testing.assert_frame_equal(
        df.sort_values(["tic", "p"]).reset_index(drop=True),
        other[df.columns].sort_values(["tic", "p"]).reset_index(drop=True),
    )
    held.append(other)
alltests = pd.concat(held).sort_values("test_snr", ascending=False)
assert (
    len(alltests) == 139
    and alltests.tic.nunique() == 84
    and alltests.test_snr.count() == 134
)
assert all((D / f"{r.tic}-{r.reserve}.fits").exists() for r in alltests.itertuples())
alltests.to_csv(R / "all_tests.csv", index=False)
a = pd.read_csv(R / "2457_clean.csv")
assert len(a) == a.cycle.nunique() == 33 and 92 not in a.cycle.values
assert np.allclose(summary(a.values), [464.07, 46.64], atol=0.02)
assert np.allclose(summary(a[a.sector >= 109].values), [347.41, 92.24], atol=0.02)
x = pd.read_csv(R / "2457_outer_coverage.csv")
assert abs(x.loc[x.cycle == 151, "nearest_inner_minutes"].item() + 14.45) < 0.01
assert len(x[x.in_cadences > 0]) == 5
assert len(pd.read_csv(R / "5392_extra.csv")) == 107
assert pd.read_csv(R / "injections.csv")["pass"].sum() == 4
assert all(
    Path(line.split("  ", 1)[1]).exists()
    for line in (R / "inputs.sha256").read_text().splitlines()
)
print(
    "Input inventory, train/reserve partition, prediction hashes, results, timing overlap and synthetic tests verified."
)
