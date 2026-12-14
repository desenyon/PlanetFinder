"""TOI-707 follow-up. Check independent timing and sensitivity to the disputed 17.5-day signal."""

from io import StringIO

import pandas as pd
from coverage35_inputs import eclipse_windows, raw
from spacecraft_fetch import get
from spectroscopy37 import prepare
from spectroscopy38 import select
from survey_inputs import VIZ
from survey_test import test
from toi669_inputs import shape

TIC = 167342439


def photometry(clocks):
    get(
        {
            "astep707": (
                VIZ,
                {
                    "-source": "J/A+A/711/A86/phot",
                    "-out.max": 250000,
                    "Star": "toi707",
                    "Inst": "ASTEP*",
                },
            )
        }
    )
    data = "\n".join(
        s for s in (raw / "astep707").read_text().splitlines() if s.startswith("toi707")
    )
    a = pd.read_csv(
        StringIO(data),
        header=None,
        sep="\t",
        names=["name", "band", "BJD", "flux", "err"],
    )
    assert len(a) == 2566 and (a.err > 0).all()
    rows = []
    for band, group in a.groupby("band"):
        t = group.BJD.to_numpy() - 2457000
        for label, clock in clocks.items():
            p, e, _h = clock
            dt = ((t - e + p / 2) % p - p / 2) * 24
            rows.append(
                {
                    "band": band.strip(),
                    "body": label,
                    "period": p,
                    "samples": len(t),
                    "start": t.min(),
                    "end": t.max(),
                    "nearest_h": min(abs(dt)),
                    "inside": sum(shape(t, clock) > 0),
                }
            )
    df = pd.DataFrame(rows)
    df.to_csv("spec38_astep.csv", index=False, float_format="%.12g")
    print(df.round(3).to_string(index=False))


def run():
    trials, x, _ns, pl, data = select()
    s = trials.query("tic==@TIC and period>28").iloc[0]
    planet = pl[pl.tic == TIC].iloc[0]
    b = (planet.pl_orbper, planet.pl_tranmid - 2457000, planet.pl_trandur)
    suspect = x[(x["TIC ID"] == TIC) & (x.TOI == 707.02)].iloc[0]
    alt = (
        suspect["Period (days)"],
        suspect["Epoch (BJD)"] - 2457000,
        suspect["Duration (hours)"],
    )
    clocks = {"b": b, "707.02": alt, "prediction": (s.period, s.t0, s.duration_h)}
    photometry(clocks)
    windows = list(eclipse_windows(x, pl, TIC))
    rows = []
    for label, masked, periods in [
        ("both", windows, [b[0], alt[0]]),
        ("only_b", [w for w in windows if w[0] > 50], [b[0]]),
        ("b_mask_both", windows, [b[0]]),
    ]:
        d = prepare(data[data.tic == TIC], masked)
        for equal in [False, True]:
            info = {
                "tic": TIC,
                "model": label,
                "period": s.period,
                "epoch": s.t0,
                "equal_nights": equal,
            }
            rows.append(test(info, d, periods, equal_nights=equal))
    results = pd.DataFrame(rows)
    results.to_csv("spec38_toi707.csv", index=False, float_format="%.12g")
    print(
        results[["model", "equal_nights", "nights", "K_ms", "cluster_ms", "tail"]]
        .round(4)
        .to_string(index=False)
    )


if __name__ == "__main__":
    run()
