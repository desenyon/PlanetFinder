"""Check how sensitive pixel localization is to individual sectors and known planets."""

from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

from centers import compare
from expand import R
from survey import catalog


def jackknife(tic, suffix):
    data = np.load(R / f"{tic}{suffix}_locations.npz")
    scores = np.maximum(data["individual"], 0) ** 2
    rows = []
    for i in range(-1, len(scores)):
        total = (
            scores.sum(axis=0) if i < 0 else np.delete(scores, i, axis=0).sum(axis=0)
        )
        j = total[2:].argmax()
        rows.append(
            [
                tic,
                suffix,
                "all" if i < 0 else str(i),
                data["east"].flat[j],
                data["north"].flat[j],
                total[0],
                total[j + 2],
            ]
        )
    return rows


if __name__ == "__main__":
    tic = 164767175
    cats = catalog()
    print("HIP 8152 file order", sorted(Path("data").glob(f"{tic}-*-tp.fits")))
    rows = jackknife(tic, "_repeat")
    for i, (p, e, h) in enumerate(cats[tic]):
        masks = [list(cats[tic][1 - i]), [5.83927226, 2457000 + 1387.25868, 3.31]]
        suffix = "_known" + str(i + 1)
        compare(
            SimpleNamespace(tic=tic, P=p, E=e - 2457000, hours=h), {tic: masks}, suffix
        )
        rows.extend(jackknife(tic, suffix))
    for tic, suffix in [
        (437259912, ""),
        (306990399, ""),
        (306990399, "_repeat"),
        (317597583, ""),
        (298070500, ""),
    ]:
        rows.extend(jackknife(tic, suffix))
    out = pd.DataFrame(
        rows, columns="tic suffix omitted_index east north target best".split()
    )
    out.to_csv(R / "location_checks.csv", index=False)
    print(
        out.groupby(["tic", "suffix"]).agg(
            {"east": ["min", "max"], "north": ["min", "max"]}
        )
    )
