"""Conditional two-period repetition test using only frozen clocks and Q14–17."""
import argparse
import hashlib
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
from scipy.stats import rankdata

import kgather
import khunt
from kvets import events, stack, stats

ROOT = Path("results/k5")
KIC = 9412623
SEED = 1618


def predictions():
    frames = []
    for path in sorted((ROOT / "frozen").glob("single*.csv")):
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        if digest != path.with_suffix(".sha256").read_text().split()[0]:
            raise ValueError(f"Changed prediction file {path}")
        frames.append(pd.read_csv(path))
    if len(frames) != 8:
        raise ValueError("Expected all eight frozen single-host batches")
    return pd.concat(frames, ignore_index=True)


def distinct(a, b):
    """Drop pairs sharing over 10% of the longer clock's predicted centers."""
    if a.p < b.p:
        a, b = b, a
    # Full mission interval, including gaps. No brightness measurements enter.
    cycles = np.arange(np.ceil((131 - a.e) / a.p), np.ceil((1592 - a.e) / a.p))
    dt = (a.e + cycles * a.p - b.e + b.p / 2) % b.p - b.p / 2
    return np.mean(abs(dt) * 24 < (a.h + b.h) / 2) <= 0.1


def moments(a):
    """Sufficient statistics of the event depths within each reserved quarter."""
    _, d, w, q = a
    return np.stack([np.bincount(q.astype(int) - 14, weights=v, minlength=4)
                     for v in (np.ones_like(w), w, w*d, w*d*d)], axis=-1)


def score(moment):
    n, w, wd, wd2 = np.moveaxis(moment, -1, 0)
    with np.errstate(invalid="ignore", divide="ignore"):
        scatter = (wd2 - wd**2 / w) / (n - 1)
        return np.where(n >= 2, wd / np.sqrt(w * np.maximum(1, scatter)), np.nan)


def pair_max(scores, pairs):
    # One weak prediction cannot be rescued by an exceptionally strong one.
    peak = np.full(scores.shape[1], -np.inf)
    for i, j in pairs:
        peak = np.fmax(peak, np.minimum(scores[i], scores[j]))
    return peak


def evaluate(job):
    k, clocks, shifts, draws = job
    rng = np.random.default_rng([SEED, int(k)])
    offsets = np.r_[0., rng.uniform(-200, 200, shifts)]
    picks = rng.integers(1, shifts + 1, (draws, 4))
    pairs = [(i, j) for i, j in combinations(range(len(clocks)), 2)
             if distinct(clocks[i], clocks[j])]
    if not pairs:
        return None
    data = stack(khunt.curves(k, hold=True))
    common, shuffled = [], []
    for r in clocks:
        m = np.stack([moments(events(data, r.p, r.e + dt, r.h)) for dt in offsets])
        s = score(m.sum(axis=1))
        # Independently verify the compressed estimator at the original times.
        np.testing.assert_allclose(s[0], stats(events(data, r.p, r.e, r.h))[2], atol=1e-7)
        common.append(s)
        shuffled.append(score(m[picks, np.arange(4)].sum(axis=1)))
    common = np.array(common)
    unlisted = [(i, j) for i, j in pairs if clocks[i].prior == clocks[j].prior == "-"]
    # Rank separately by clock to allow for each star's variability. Count ties
    # against the candidate. Treat missing scores as the least significant.
    quarter = np.column_stack((common[:, 0], shuffled))

    def ranks(v):
        return rankdata(np.nan_to_num(v, nan=-np.inf), axis=1, method="min") / v.shape[1]

    ranked = ranks(common)
    ranked_q = ranks(quarter)
    outputs = {}
    for label, subset in (("all", pairs), ("unmatched", unlisted)):
        if not subset:
            continue
        outputs[label] = (len(subset), pair_max(common, subset),
                          pair_max(quarter, subset),
                          pair_max(ranked, subset), pair_max(ranked_q, subset))
    if k == KIC:
        print("Target periods and Q14–17 scores", list(zip([r.p for r in clocks],
                                                            common[:, 0].tolist())))
    return k, outputs


def main(args):
    if args.shifts <= 0 or args.draws <= 0:
        raise ValueError("Specify positive trial counts")
    groups = predictions().groupby("kic")
    jobs = [(int(k), [SimpleNamespace(**row) for row in frame.to_dict("records")],
             args.shifts, args.draws) for k, frame in groups if len(frame) > 1]
    if args.fetch:
        from concurrent.futures import ThreadPoolExecutor
        with ThreadPoolExecutor(args.workers) as pool:
            ok = list(pool.map(fetch, [j[0] for j in jobs]))
        if not all(ok):
            raise RuntimeError("Incomplete download")
    khunt.refs()
    with ProcessPoolExecutor(args.workers) as pool:
        results = dict(r for r in pool.map(evaluate, jobs) if r is not None)
    for label in ("all", "unmatched"):
        subset = [v[label] for v in results.values() if label in v]
        print(label, len(subset), "stars", sum(row[0] for row in subset), "pairs")
        for i, test in enumerate(("common raw", "quarter raw", "common rank", "quarter rank"), 1):
            target = results[KIC][label][i]
            trials = np.max([row[i] for row in subset], axis=0)[1:]
            print(test, "target", target[0], "hits on target", sum(target[1:] >= target[0]),
                  "hits anywhere", sum(trials >= target[0]), "out of", len(trials))


def fetch(k):
    return kgather.download(k, hold=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--shifts", type=int, default=4096)
    parser.add_argument("--draws", type=int, default=20000)
    main(parser.parse_args())
