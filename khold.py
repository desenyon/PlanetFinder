"""Register one set of timings per selected signal before opening the reserved Kepler quarters."""

import hashlib
import sys
from concurrent.futures import ThreadPoolExecutor

import pandas as pd

from kgather import download
from kvets import R, curves, details, events, stack, table


def freeze(tag):
    f = table()
    done = set()
    for path in (R / "frozen").glob("*.csv"):
        done.update(pd.read_csv(path).kic)
    f = f[~f.kic.isin(done)]
    # Preserve the complete training list, including controls and catalog matches.
    if R.name == "k6":
        f = f.query(
            "snr>=5.8 and first>=1.6 and last>=1.6 and ne>=5 and (abs(oe)<3 or oe.isna()) and loo>=4.3 and ratio<1.65"
        )
    else:
        f = f.query(
            "snr>=5.55 and first>=1.5 and last>=1.5 and ne>=6 and abs(oe)<3.8 and loo>=4.3"
        )
    if f.empty:
        return
    f = f.drop_duplicates(["kic", "p"]).groupby("kic").head(8)
    assert all(not (R / f"ready/{k}-hold.txt").exists() for k in f.kic.unique())
    path = R / f"frozen/{tag}.csv"
    f.to_csv(path, index=False, mode="x")
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    path.with_suffix(".sha256").write_text(digest + "  " + str(path) + "\n")
    print(tag, len(f), f.kic.nunique(), digest, flush=True)
    return path


def test(path):
    assert (
        hashlib.sha256(path.read_bytes()).hexdigest()
        == path.with_suffix(".sha256").read_text().split()[0]
    )
    f = pd.read_csv(path)
    with ThreadPoolExecutor(7) as pool:
        list(pool.map(lambda k: download(k, True), f.kic.unique()))
    rows = []
    for k, group in f.groupby("kic"):
        if not (R / f"ready/{k}-hold.txt").exists():
            continue
        obs = curves(k, hold=True)
        if not obs:
            continue
        data = stack(obs)
        for r in group.itertuples():
            m = details(events(data, r.p, r.e, r.h))
            rows.append(
                dict(**r._asdict(), **{"test_" + key: v for key, v in m.items()})
            )
    g = pd.DataFrame(rows).sort_values("test_snr", ascending=False)
    g.to_csv(R / f"hold-{path.stem}.csv", index=False)
    print(
        g[
            [
                "kic",
                "p",
                "h",
                "dep",
                "err",
                "snr",
                "test_dep",
                "test_err",
                "test_snr",
                "prior",
            ]
        ]
        .head(8)
        .round(4)
        .to_string(index=False)
    )


if __name__ == "__main__":
    (R / "frozen").mkdir(exist_ok=True)
    path = R / f"frozen/{sys.argv[1]}.csv"
    if not path.exists():
        path = freeze(sys.argv[1])
    if path:
        test(path)
