import pandas as pd, numpy as np
from pathlib import Path

rows = []
for f in sorted(Path("results").glob("*.csv")):
    key, name, variant, n, seed = f.stem.split("_")
    a = pd.read_csv(f)
    assert abs(a.prob.sum() - 1) < 1e-6 and (a.prob >= 0).all()
    target = a.iloc[0].ID
    fpp = 1 - a.prob[a.scenario.isin(["TP", "PTP", "DTP"])].sum()
    nfpp = a.prob[a.ID != target].sum()
    rows.append(
        [
            key,
            name,
            variant,
            int(n),
            int(seed),
            fpp,
            nfpp,
            a.prob[a.scenario.str.contains("EB")].sum(),
        ]
    )
d = pd.DataFrame(
    rows, columns=["key", "name", "variant", "N", "seed", "FPP", "NFPP", "EB"]
)
d.to_csv("trials.csv", index=False)
print(
    d.groupby(["key", "name", "variant", "N"])
    .agg(
        count=("seed", "size"),
        FPP=("FPP", "mean"),
        std=("FPP", "std"),
        minf=("FPP", "min"),
        maxf=("FPP", "max"),
        NFPP=("NFPP", "mean"),
        maxn=("NFPP", "max"),
        EB=("EB", "mean"),
    )
    .round(7)
    .to_string()
)
