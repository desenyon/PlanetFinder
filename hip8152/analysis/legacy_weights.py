"""Keep exposure times, but give every observed night the same total squared weight."""

import harps_survey
import numpy as np
import pandas as pd
from legacy_survey import BASE, datasets
from survey_inputs import match, read
from survey_test import test


def templates():
    _, _, _, _, catalog, _ = read()
    tks = match()[1]
    assert len(tks) == 56
    for info, d, known in tks:
        yield "tks", info, d, known
    harps_survey.acquire()
    harps = harps_survey.inputs()[1]
    for label, frame, rv, col in [
        ("harps", pd.read_csv(BASE / "harps_screen.csv"), harps, "Name"),
        (
            "cls34",
            pd.read_csv("legacy34_screen.csv").query("primary"),
            datasets("cls34")[2],
            "host",
        ),
    ]:
        for r in frame.itertuples():
            d = rv[rv[col] == r.host].sort_values("BJD")
            assert len(d) == r.visits
            known = catalog[catalog.tic == r.tic].pl_orbper.dropna().tolist()
            assert r.known == len(known)
            yield (
                label,
                {"tic": r.tic, "host": r.host, "period": r.period, "epoch": r.epoch},
                d,
                known,
            )


def run():
    results = []
    for label, info, d, known in templates():
        row = test(info, d, known, equal_nights=True)
        results.append(
            dict(
                survey=label,
                **{
                    k: row[k]
                    for k in [
                        "host",
                        "tic",
                        "period",
                        "visits",
                        "nights",
                        "K_ms",
                        "cluster_ms",
                        "leave_min",
                        "leave_max",
                        "tail",
                    ]
                },
            )
        )
    out = pd.DataFrame(results)
    assert len(out) == 66
    out["adjusted"] = np.minimum(1, 66 * out["tail"])
    out["flag"] = (out.adjusted < 0.01) & (out.K_ms > 0) & (out.leave_min > 0)
    out.to_csv("legacy34_balance.csv", index=False, float_format="%.12g")
    print(out.nsmallest(5, "tail").round(5).to_string(index=False))
    print(out[out.tic == 256364928].round(5).to_string(index=False))


if __name__ == "__main__":
    run()
