"""Retest residual detections with known planets masked, checking shifted phases."""

import numpy as np
import pandas as pd

from expand import R
from validation import catalog, depths, obs_for, quick, summary
from vet import fit, predictions


def run():
    df = pd.read_csv(R / "retest.csv")
    hits = df.query(
        "not alias and snr>6 and train>3 and test>3 and abs(half)<4 and chi<4 and abs(odd_even)<4"
    ).drop_duplicates("tic")
    public = pd.read_csv("data/alternate/all_signals_toi_hosts.csv.gz")
    results = []
    for r in hits.itertuples():
        tic = r.tic
        cats = catalog()
        prior = public.query("tic==@tic and abs(period-@r.p)<.002")
        if len(prior):
            a = prior.iloc[0]
            p, e, h = a.period, a.t0, a.duration_h
        else:
            p, e, h = r.p, r.epoch, r.hours
        if tic in (306990399, 286763141):
            b = public.query("tic==@tic and rank==1").iloc[0]
            cats[tic] = list(cats[tic]) + [(b.period, b.t0 + 2457000, b.duration_h)]
        obs = obs_for(tic, cats)
        ext = [o for o in quick(tic, cats) if o[0] not in {s for s, *_ in obs}]
        combined = obs + ext
        a = depths(combined, p, e, h)
        pd.DataFrame(a, columns=["sector", "cycle", "btjd", "ppm", "err"]).to_csv(
            R / f"{tic}_repeat.csv", index=False
        )
        d, err = summary(a)
        chi = np.mean(((a[:, 3] - d) / a[:, 4]) ** 2)
        if tic == 164767175:
            for group in [a[a[:, 0] <= 97], a[a[:, 0] > 97]]:
                print("HIP", len(group), summary(group))
        if len(ext):
            print(tic, "QLP additional", summary(depths(ext, p, e, h)))
        test = np.array(
            [
                summary(depths(combined, p, e, h, shift))
                for shift in np.linspace(0.32, p - 0.32, 100)
            ]
        )
        snr = test[:, 0] / test[:, 1]
        (pf, ef, hf, dfit), cov = fit(combined, p, e, h)
        if tic in (306990399, 164767175):
            g = pd.read_csv(f"data/{tic}-gaia.csv").iloc[0]
            predictions(pf, ef, hf, cov, g.ra, g.dec, f"round2/{tic}_repeat_")
        second = summary(depths(combined, p, e, h, p / 2))
        results.append(
            [
                tic,
                bool(len(prior)),
                p,
                len(a),
                d,
                err,
                d / err,
                chi,
                np.nanstd(snr),
                np.nanmax(snr),
                np.nanmin(snr),
                second[0] / second[1],
                pf,
                ef,
                hf,
                dfit,
                np.sqrt(cov[3, 3]),
            ]
        )
    data = pd.DataFrame(
        results,
        columns="tic listed period windows depth error ratio mean_chisq control_sd largest smallest half_sigma P E hours ppm derr".split(),
    )
    data.to_csv(R / "repeat.csv", index=False)
    print(data.round(4).to_string(index=False))


if __name__ == "__main__":
    run()
