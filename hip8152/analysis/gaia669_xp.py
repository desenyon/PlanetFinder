"""Measure Gaia XP flux and color at the two fixed clocks, tracking quality flags."""

import numpy as np
import pandas as pd
from epoch_spectra import integral
from gaia669 import mad, read
from gaia669_epoch_inputs import NEAR
from gaia669_fetch import HOST
from independent_flux import btjd
from toi669_inputs import CLOCK, shape


def channels():
    d = read("xpe").set_index("transit_id").sort_index()
    crowd = read("xpq").set_index("transit_id")
    phot = read("phot").query("source_id==@HOST").set_index("transit_id")
    assert d.index.is_unique and set(d.index) == set(phot.index)
    assert d.source_id.eq(HOST).all() and crowd.source_id.eq(HOST).all()
    assert np.array_equal(
        ((d.bp_ccd_proc_flags | d.rp_ccd_proc_flags) & 8192) != 0,
        d.index.isin(crowd.index),
    )
    rows = []
    for band in ["bp", "rp"]:
        a = d.filter(regex="^" + band + "_").rename(columns=lambda col: col[3:])
        for r in a.dropna(subset=["flux", "obs_time"]).itertuples():
            if (
                len(r.masked_samples) > 0
                or not np.isfinite(r.pseudo_wavelength + r.flux + r.flux_error).all()
            ):
                continue
            t = float(btjd(r.obs_time, "TCB"))
            assert abs(t - float(btjd(phot.loc[r.Index, "g_obs_time"], "TCB"))) < 0.005
            c = float(shape(t, CLOCK["c"]))
            ids = (
                []
                if r.Index not in crowd.index
                else crowd.loc[r.Index, band + "_untreated_blending_sources"]
            )
            if c > 0:
                assert set(ids) == set(NEAR)
            rows.append(
                {
                    "transit_id": r.Index,
                    "band": band,
                    "gate": r.gate,
                    "clean": (r.ccd_proc_flags & 511) == 0,
                    "t": t,
                    "b": float(shape(t, CLOCK["b"])),
                    "c": c,
                    "flux": integral(
                        r.pseudo_wavelength.astype(float), r.flux.astype(float)
                    ),
                }
            )
    return pd.DataFrame(rows)


def estimate(d, band, label):
    out = []
    # Both visits of c use gate 4 in each channel. Use the same gate
    # selection for b so the comparison has the same detector response.
    a = d.query("gate==4")
    if label == "strict":
        a = a[a.clean]
    baseline = a.query("b==0 and c==0").flux.to_numpy()
    assert len(baseline) >= 6
    level = np.median(baseline)
    noise = (1 - baseline / level) * 1e6
    scatter = max(mad(noise), np.std(noise, ddof=1))
    for clock in CLOCK:
        hit = a[a[clock] > 0]
        n = hit.shape[0]
        if n == 0:
            continue
        ref = np.rint((hit.t - CLOCK[clock][1]) / CLOCK[clock][0])
        z = hit[clock].to_numpy()
        y = hit.flux.to_numpy()
        op = z / (z @ z)
        value = op @ ((1 - y / level) * 1e6)
        ppm = 484 if clock == "c" else 766
        response = op @ ((1 - y * (1 - z * ppm * 1e-6) / level) * 1e6) - value
        # Allow fully correlated noise for the samples of one event.
        scale = np.linalg.norm([sum(op[ref == i]) for i in np.unique(ref)])
        out.append(
            {
                "clock": clock,
                "channel": band,
                "selection": label,
                "off": len(baseline),
                "hits": n,
                "events": ref.nunique(),
                "depth_ppm": value,
                "error_scale_ppm": scatter * scale,
                "injected_ppm": ppm,
                "gain": response / ppm,
            }
        )
    return out


def run():
    d = channels()
    rows = []
    for band in ["bp", "rp", "bp_over_rp"]:
        if band == "bp_over_rp":
            a = d.query("band=='bp'").set_index("transit_id")
            b = d.query("band=='rp' and gate==4").set_index("transit_id")
            a = a.loc[a.index.intersection(b.index)].copy()
            a["flux"] /= b.loc[a.index, "flux"]
            a["clean"] &= b.loc[a.index, "clean"]
            # A fractional change of BP/RP with BP as the time reference.
        else:
            a = d[d.band == band]
        for sample in ["strict", "include_prefilter"]:
            rows.extend(estimate(a, band, sample))
    out = pd.DataFrame(rows)
    print(out.round(4).to_string(index=False))
    out.to_csv("gaia669_xp.csv", index=False, float_format="%.10g")


if __name__ == "__main__":
    run()
