"""Assess the second, disjoint CHEOPS sample and repeat hypotheses across releases."""

import numpy as np
import pandas as pd
from coverage35 import combine
from coverage35_inputs import BASE, catalogs


def run():
    x, ns, _, _ = catalogs()
    a = pd.read_csv(BASE / "coverage35_fits.csv")
    b = pd.read_csv("geneva36_fits.csv")
    assert set(a.obs).isdisjoint(b.obs)
    periods = pd.read_csv("geneva36_inventory.csv")
    periods = periods[periods.potential > 0]
    ratios = []
    for r in periods.itertuples():
        values = (
            x.loc[x["TIC ID"] == r.tic, "Period (days)"].dropna().tolist()
            + ns.loc[ns.tic == r.tic, "pl_orbper"].dropna().tolist()
        )
        grid = [
            (abs(r.p * i / (p * j) - 1), p, j, i)
            for p in values
            if p > 0
            for i in range(1, 9)
            for j in range(1, 9)
            if np.gcd(i, j) == 1
        ]
        if grid:
            gap, p, m, n = min(grid)
            if gap < 0.005:
                ratios.append(
                    {
                        "tic": r.tic,
                        "p": r.p,
                        "known": p,
                        "numerator": m,
                        "denominator": n,
                        "error_ppm": gap * 1e6,
                    }
                )
    rows = []
    for (tic, p, mode), second in b.groupby(["tic", "p", "mode"]):
        first = a[(a.tic == tic) & (a.p == p) & (a["mode"] == mode)]
        if first.empty:
            continue
        assert abs(first.ppm.iloc[0] - second.ppm.iloc[0]) < 1e-6
        allrows = pd.concat([first, second], ignore_index=True)
        results = combine(allrows)
        rows.append(
            dict(
                tic=tic,
                target=second.target.iloc[0],
                p=p,
                mode=mode,
                ppm=second.ppm.iloc[0],
                esa=combine(first)["depth"],
                geneva=combine(second)["depth"],
                **results,
            )
        )
    for name, data in [("ratios", ratios), ("pooled", rows)]:
        df = pd.DataFrame(data)
        df.to_csv("geneva36_" + name + ".csv", index=False, float_format="%.12g")
        if name == "pooled":
            df = df.query("mode=='linear'").sort_values("z")
        else:
            df = df.sort_values("error_ppm")
        print(name, len(df))
        print(df.head(5).round(4).to_string(index=False))


if __name__ == "__main__":
    run()
