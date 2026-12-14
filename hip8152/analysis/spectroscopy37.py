"""Independent survey of fixed TESS phases in additional DACE instrument series."""

import numpy as np
import pandas as pd
from coverage35_inputs import eclipse_windows
from spectroscopy37_inputs import inputs
from survey_inputs import near
from survey_test import test


def prepare(raw, windows, include_flagged=False):
    d = raw[np.isfinite(raw.RVel + raw.e_RVel) & (raw.e_RVel > 0)].copy()
    if not include_flagged:
        d = d[d.drs_qc == 1]
    for p, e, h, phase in windows:
        for off in (0, phase):
            d = d[abs((d.t - e - p * off + p / 2) % p - p / 2) * 24 > h / 2 + 0.4]
    d = d[d.groupby("Inst").night.transform("nunique") >= 5]
    dev = abs(d.RVel - d.groupby("Inst").RVel.transform("median"))
    scale = 1.4826 * dev.groupby(d.Inst).transform("median")
    good = d[dev <= 8 * np.maximum(scale, d.e_RVel)].copy()
    return good[good.groupby("Inst").night.transform("nunique") >= 5]


def usable(d, known):
    return d.night.nunique() >= max(20, 10 + d.Inst.nunique() + 2 + 2 * len(known))


def analyze(sample, prefix, family):
    predictions, x, ns, pl, data = sample
    rows = []
    controls = []
    coverage = []
    activity = []
    for tic, g in data.groupby("tic"):
        windows = list(eclipse_windows(x, pl, tic))
        known = []
        for p in list(ns.loc[ns.tic == tic, "pl_orbper"].dropna()) + [
            w[0] for w in windows
        ]:
            if p > 0 and not near(p, known, False):
                known.append(p)
        for qc in ["primary", "including_flagged"]:
            d = prepare(g, windows, qc != "primary")
            ready = usable(d, known)
            coverage.append(
                {
                    "tic": tic,
                    "sample": qc,
                    "original": len(g),
                    "eligible": len(d),
                    "nights": d.night.nunique(),
                    "known": len(known),
                    "ready": ready,
                }
            )
            if not ready:
                continue
            for sig in predictions[predictions.tic == tic].itertuples():
                info = {"tic": tic, "period": sig.period, "epoch": sig.t0, "sample": qc}
                for equal in [False, True]:
                    r = test(info, d, known, equal_nights=equal)
                    rows.append(
                        dict(
                            **r, equal_nights=equal, adjusted=min(1, family * r["tail"])
                        )
                    )
                if qc != "primary":
                    continue
                for key in ["ccf_bispan", "ccf_fwhm", "spectro_smw"]:
                    subset = d[np.isfinite(d[key])].copy()
                    if not usable(subset, known) or subset[key].std() == 0:
                        continue
                    subset["RVel"] = subset[key]
                    value = test(info, subset, known, draws=2000, equal_nights=True)
                    activity.append(
                        {
                            "tic": tic,
                            "period": sig.period,
                            "tracer": key,
                            "nights": value["nights"],
                            "amplitude": value["K_ms"],
                            "error": value["cluster_ms"],
                        }
                    )
            if qc != "primary":
                continue
            for planet in ns[(ns.tic == tic) & (ns.tran_flag == 1)].itertuples():
                if not np.isfinite(planet.pl_tranmid + planet.pl_orbper):
                    continue
                others = [p for p in known if not near(p, [planet.pl_orbper], False)]
                info = {
                    "tic": tic,
                    "planet": planet.pl_name,
                    "period": planet.pl_orbper,
                    "epoch": planet.pl_tranmid - 2457000,
                }
                controls.append(test(info, d, others, draws=20000))
    fits = pd.DataFrame(rows)
    fits["flag"] = (fits.adjusted < 0.01) & (fits.leave_min > 0) & (fits.K_ms > 0)
    for name, tab in [
        ("coverage", pd.DataFrame(coverage)),
        ("screen", fits),
        ("controls", pd.DataFrame(controls)),
        ("activity", pd.DataFrame(activity)),
    ]:
        print(name, len(tab), tab.tic.nunique())
        tab.to_csv(prefix + "_" + name + ".csv", index=False, float_format="%.12g")
    print(
        fits[fits["sample"] == "primary"]
        .nsmallest(8, "tail")[
            [
                "tic",
                "period",
                "equal_nights",
                "visits",
                "nights",
                "K_ms",
                "cluster_ms",
                "leave_min",
                "tail",
                "adjusted",
            ]
        ]
        .round(5)
        .to_string(index=False)
    )


if __name__ == "__main__":
    analyze(inputs(), "spec37", 142)
