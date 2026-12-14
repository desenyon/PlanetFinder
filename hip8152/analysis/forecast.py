"""Illustrative follow-up targets at fixed transit timing, with uncorrelated errors."""

import csv
import math
from pathlib import Path

MEASUREMENTS = Path(__file__).resolve().parents[1] / "measurements"


def additional_rvs(k, current_error, noise, target=5):
    """Expected precision for a sinusoid sampled uniformly in orbital phase."""
    required_information = (target / k) ** 2
    existing_information = current_error**-2
    # Phase average of sin^2 is 1/2. Ignore new nuisance parameter covariances.
    return max(
        0, math.ceil(2 * noise**2 * (required_information - existing_information))
    )


def read_values():
    with (MEASUREMENTS / "rv_summary.csv").open() as stream:
        row = next(r for r in csv.DictReader(stream) if r[""] == "combined")
        k, err = float(row["K"]), float(row["formal"])
    with (MEASUREMENTS / "photometry.csv").open() as stream:
        row = next(
            r
            for r in csv.DictReader(stream)
            if r["key"] == "hip" and r["test"] == "all"
        )
        depth = float(row["depth"])
    return k, err, depth


if __name__ == "__main__":
    k, err, depth = read_values()
    print(f"New photometry alone, expected 5 sigma: depth error <= {depth / 5:.2f} ppm")
    for noise in (50, 75, 100, 125):
        print(
            f"  {noise} ppm depth error per independent visit: {math.ceil((5 * noise / depth) ** 2)} visits"
        )
    print(f"Joint RV fit, expected 5 sigma: amplitude error <= {k / 5:.3f} m/s")
    for signal in (k, 0.63):
        for noise in (1.0, 1.5, 2.0):
            print(
                f"  K={signal:.3f}, effective noise={noise:.1f} m/s: {additional_rvs(signal, err, noise)} additional RVs"
            )
