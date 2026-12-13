"""TRICERATOPS sensitivity analysis using independent temporal bins of Q12-17 short cadence only."""

import pickle
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits

D = Path("data/k4")
R = Path("results/k4")


def setup():
    # Adopt the outer edge of each WIYN bin, retain the 5-sigma limit.
    a = np.array(
        [
            [float(line.split()[0].split("-")[1]), float(line.split()[-1])]
            for line in open(D / "1909Pd-SH20110911a.dat")
            if not line.startswith("#")
        ]
    )
    b = np.loadtxt(D / "1909Ia-jw56854.83027a.tbl")
    b = b[(b[:, 0] >= 0.15) & (b[:, 0] <= 8)]
    for name, arr in [("Vis", a), ("K", b)]:
        arr[:, 1] = np.minimum.accumulate(arr[::-1, 1])[::-1]
        # No extrapolated sensitivity to very faint stars beyond the measured range.
        arr = np.vstack([arr, [8.1, arr[-1, 1] + 0.001]])
        np.savetxt(R / f"cc_{name}.csv", arr, delimiter=",")
    a = pd.read_csv(R / "short.csv")
    m = pd.read_csv(R / "models.csv").query('sample=="mix"').iloc[0]
    x = ((a.t - m.bkjd + 0.5 * m.p) % m.p - 0.5 * m.p) * 24
    a["offset"] = x
    a = a[abs(x) < 1.5].copy()
    b = (
        a.groupby(np.floor(a.offset * 10))
        .agg(t=("offset", "mean"), y=("y", "mean"), sem=("y", "sem"), n=("y", "size"))
        .reset_index(drop=True)
    )
    b.to_csv(R / "sc_binned.csv", index=False)
    noise = max(np.sqrt(np.mean(b["sem"] ** 2)), np.std(b.y[abs(b.t) > 0.48], ddof=1))
    print("sc noise", noise, flush=True)
    return m, b, noise


def calc(N, seed, contrast=True, errscale=1):
    m, b, noise = setup()
    with open(D / "trinputs.pkl", "rb") as f:
        t = pickle.load(f)
    assert t.trilegal_fname and Path(t.trilegal_fname).exists()
    with fits.open(D / "pixels/10130039-3.fits.gz") as f:
        row, col = np.where((f[2].data & 2) > 0)
        ap = np.column_stack([col + f[1].header["1CRV4P"], row + f[1].header["2CRV4P"]])
    t.calc_depths(tdepth=m.depth * 1e-6, all_ap_pixels=[ap])
    print(
        t.stars[["ID", "Tmag", "fluxratio", "tdepth", "mass", "rad", "Teff"]],
        flush=True,
    )
    np.random.seed(seed)
    kw = {}
    if contrast:
        kw = dict(
            contrast_curve_file=[str(R / "cc_Vis.csv"), str(R / "cc_K.csv")],
            filt=["Vis", "K"],
        )
    stamp = time.time()
    t.calc_probs(
        time=b.t.values / 24,
        flux_0=1 + b.y.values * 1e-6,
        flux_err_0=noise * errscale * 1e-6,
        P_orb=float(m.p),
        exptime=0.1 / 24,
        nsamples=5,
        parallel=True,
        N=N,
        verbose=1,
        dilution_corrected=False,
        **kw,
    )
    print("FPP", t.FPP, "NFPP", t.NFPP, "run", time.time() - stamp, flush=True)
    t.probs.to_csv(R / f"tri_{N}_{seed}_{contrast}_{errscale}.csv", index=False)
    print(t.probs.nlargest(6, "prob").to_string(index=False))


if __name__ == "__main__":
    calc(
        int(sys.argv[1]),
        int(sys.argv[2]),
        "bare" not in sys.argv,
        1.25 if "wide" in sys.argv else 1,
    )
