"""Evaluate the fixed TESS clock on separate reductions of the same visits."""

from pathlib import Path
import numpy as np
import pandas as pd
from astropy.io import fits
from join import table, esps, fit, orbits
from robust_rv import check
from activity import model
from ground import phase, hip


def save(name, rows):
    data = pd.DataFrame(rows)
    print(data.round(4).to_string(index=False))
    data.to_csv("spectral_" + name + ".csv", index=False, float_format="%.7g")


def summarize(d, label, trend=0):
    b, se, *_ = fit(d, trend=trend, output=False)
    f, fe, *_ = fit(d, trend=trend, free=True, output=False)
    return dict(
        sample=label,
        n=len(d),
        b=b[-3],
        b_err=se[-3],
        c=b[-2],
        c_err=se[-2],
        K=b[-1],
        error=se[-1],
        sigma=b[-1] / se[-1],
        free_K=f[-2],
        free_Kerr=fe[-2],
        cos=f[-1],
        cos_err=fe[-1],
    )


def paired(one, two, berv):
    # Unweighted paired velocity differences. Cluster uncertainty by night.
    t = one.BJD.to_numpy() - 2457000
    y = one.RVel.to_numpy() - two.RVel.to_numpy()
    X = np.column_stack(
        [np.ones(len(y))] + [-np.sin(2 * np.pi * (t - e) / p) for p, e in orbits]
    )
    L = np.linalg.pinv(X)
    b = L @ y
    nights = np.floor(t)
    scores = (nights == np.unique(nights)[:, None]) @ (L[-1] * (y - X @ b))
    return dict(
        diff_K=b[-1],
        diff_cluster=np.linalg.norm(scores) * np.sqrt(len(scores) / (len(scores) - 1)),
        diff_berv_r=np.corrcoef(y, berv)[0, 1],
        diff_sd=y.std(),
    )


def run():
    original = esps().reset_index(drop=True)
    hi = table()
    headers = [fits.getheader(p) for p in Path("raw").glob("*.head")]
    berv = np.array(
        [h["ESO QC BERV"] for h in sorted(headers, key=lambda h: h["ESO QC BJD"])]
    )
    velocities = pd.read_csv("raw/template_rv.csv")
    results = [summarize(hi, "HIRES")]
    comparisons = []
    bands = {}
    for name, v in velocities.groupby("band", sort=False):
        v = v.reset_index(drop=True)
        np.testing.assert_allclose(v.BJD, original.BJD, rtol=0, atol=1e-7)
        v[["bis", "fwhm"]] = original[["bis", "fwhm"]]
        bands[name] = v
        comparisons.append(
            dict(
                band=name,
                gain=np.polyfit(v.injected, v.recovered, 1)[0],
                scatter=np.std(v.recovered - v.injected),
                median_error=v.e_RVel.median(),
                min_blocks=v.blocks.min(),
                max_blocks=v.blocks.max(),
                ccf_r=v.RVel.corr(original.RVel),
                **paired(v, original, berv),
            )
        )
        results.extend(
            [
                summarize(v, name),
                summarize(pd.concat([hi, v], ignore_index=True), name + "+HIRES"),
            ]
        )
    primary = bands["primary"]
    d = pd.concat([hi, primary], ignore_index=True)
    assert d.BJD.nunique() == len(d) == 120 and len(primary) == 26
    outside = np.logical_and.reduce(
        [abs(phase(d.BJD - 2457000, p, e)) > h / 2 for p, e, h in hip.values()]
    )
    results.extend(
        [
            summarize(d, "joint_linear", 1),
            summarize(d, "joint_quadratic", 2),
            summarize(d[outside], "joint_outside_transits"),
            summarize(
                pd.concat([hi, primary[primary.BJD > 2459580.5]], ignore_index=True),
                "joint_ESP2022",
            ),
        ]
    )
    save("fits", results)
    save("checks", comparisons)
    save(
        "colors",
        [
            dict(pair=a + "-" + b, **paired(bands[a], bands[b], berv))
            for a, b in [("blue", "green"), ("primary", "red_check")]
        ],
    )
    save(
        "nights",
        [
            dict(sample=label, **check(sub))
            for label, sub in [("primary", primary), ("joint", d)]
        ],
    )
    common = pd.concat(
        [hi.dropna(subset=["SHK"]), primary.dropna(subset=["fwhm", "bis"])],
        ignore_index=True,
    )
    trials = [model(d, harmonics=True)]
    for tau in (0, 1, 3, 6, 10, 20, 40):
        trials.extend([model(d, tau=tau), model(common, proxies=True, tau=tau)])
    save("activity", trials)


if __name__ == "__main__":
    run()
