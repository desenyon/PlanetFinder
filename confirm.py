"""Check previously detected periods on aperture flux and shorter detrending timescales."""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from centers import compare
from expand import R
from profiles import profile
from validation import catalog, depths, obs_for, summary


def run():
    results = []
    centers = []
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.1))
    fig.subplots_adjust(left=0.094, right=0.97, top=0.76, bottom=0.17, wspace=0.30)
    fig.text(
        0.035,
        0.91,
        "Additional dips after masking companion transits",
        fontsize=17,
        weight="bold",
        color="#123652",
    )
    fig.text(
        0.035,
        0.83,
        "TESS photometry in 20-minute bins with formal errors and a fitted trapezoid. The vertical scales differ.",
        fontsize=10,
    )
    for r in pd.read_csv(R / "repeat.csv").itertuples():
        tic = r.tic
        cats = catalog()
        if tic in (306990399, 286763141):
            b = (
                pd.read_csv("data/alternate/all_signals_toi_hosts.csv.gz")
                .query("tic==@tic and rank==1")
                .iloc[0]
            )
            cats[tic] = list(cats[tic]) + [(b.period, b.t0 + 2457000, b.duration_h)]
        if tic in (306990399, 164767175):
            centers.append(compare(r, cats, suffix="_repeat"))
            profile(
                axes[int(tic == 164767175)],
                tic,
                "HIP 8152" if tic == 164767175 else "TOI-5034",
                r,
                cats,
                suffix="_repeat",
            )
        for flux in ["PDCSAP_FLUX", "SAP_FLUX"]:
            obs = obs_for(tic, cats, flux)
            for window in [30, 10]:
                if window == 10:
                    obs = [
                        (
                            s,
                            t,
                            y
                            - pd.Series(y, index=pd.to_timedelta(t, unit="D"))
                            .rolling("10h", center=True)
                            .median()
                            .values,
                            sig,
                        )
                        for s, t, y, sig in obs
                    ]
                a = depths(obs, r.P, r.E, r.hours)
                d, u = summary(a)
                odd, oe = summary(a[a[:, 1] % 2 == 1])
                even, ee = summary(a[a[:, 1] % 2 == 0])
                half, he = summary(depths(obs, r.P, r.E, r.hours, r.P / 2))
                loo = [summary(a[a[:, 0] != s])[0] for s in np.unique(a[:, 0])]
                results.append(
                    [
                        tic,
                        flux,
                        window,
                        len(a),
                        d,
                        u,
                        (odd - even) / np.hypot(oe, ee),
                        half,
                        he,
                        min(loo),
                        max(loo),
                    ]
                )
    header = pd.read_csv(R / "centers.csv").columns
    pd.DataFrame(centers, columns=header).to_csv(R / "repeat_centers.csv", index=False)
    pd.DataFrame(
        results,
        columns="tic flux window count depth error odd_even_sigma half half_error omit_min omit_max".split(),
    ).to_csv(R / "confirm.csv", index=False)
    fig.savefig(R / "additional.png", dpi=180)


if __name__ == "__main__":
    run()
