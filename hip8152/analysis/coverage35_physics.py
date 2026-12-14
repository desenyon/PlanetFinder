"""Post-screen checks on the two leading positive tests and the sharpest depth prediction."""

import numpy as np
import pandas as pd
from astropy.constants import G
from coverage35 import fit
from coverage35_inputs import lightcurve, raw
from scipy.optimize import brentq
from scipy.stats import norm
from spacecraft_fetch import get, tap

QUERY = "select pl_name,tic_id,pl_orbper,pl_tranmid,pl_trandur,pl_trandep,st_dens,st_denserr1,st_denserr2,st_rad,st_mass,pl_ratror,pl_ratdor,pl_imppar,st_rad_reflink,st_mass_reflink,st_dens_reflink from pscomppars where tic_id in ('TIC 27848472','TIC 16740101','TIC 82308728')"


def geometry(sig, star):
    k = np.sqrt(sig.ppm / 1e6)
    p = sig.p
    # Mid-transit at apoastron, zero impact parameter and negligible planet mass.
    c = 3 * np.pi / (G.cgs.value * (86400 * p) ** 2)
    a = (star.st_dens / c) ** (1 / 3)
    rho = c * ((1 + k) / np.sin(np.pi * sig.h / (24 * p))) ** 3

    def width(e):
        delta = np.arcsin((1 + k) / (a * np.sqrt(1 - e**2)))
        return 24 * p / np.pi * (delta + e * np.sin(delta))

    emax = 1 - (1 + k) / a
    if width(0) >= sig.h:
        need = 0.0
    elif width(emax) < sig.h:
        need = np.nan
    else:
        need = brentq(lambda e: width(e) - sig.h, 0, emax)
    return {
        "density": star.st_dens,
        "density_err": star.st_denserr1,
        "circular_limit": rho,
        "circular_h": width(0),
        "grazing_periastron_h": width(emax),
        "required_e": need,
        "periastron_rstar": a * (1 - need),
        "apastron_rstar": a * (1 + need),
        "known_a_rstar": star.pl_ratdor,
    }


def run():
    get(
        {"physical35": tap("https://exoplanetarchive.ipac.caltech.edu/TAP/sync", QUERY)}
    )
    stars = pd.read_csv(raw / "physical35")
    tests = pd.read_csv("coverage35_inventory.csv")
    joint = pd.read_csv("coverage35_joint.csv").query("mode=='linear'")
    chosen = [
        joint.nlargest(1, "z").iloc[0],
        joint[joint.group == "velocity"].nlargest(1, "z").iloc[0],
        joint.nlargest(1, "expected_z").iloc[0],
    ]
    assert {r.tic for r in chosen} == {27848472, 82308728, 16740101}
    visits = pd.read_csv(raw / "esa35")
    from astropy.time import Time

    checks = []
    controls = []
    for sig in chosen:
        s = tests[(tests.tic == sig.tic) & (abs(tests.p - sig.p) < 1e-8)].iloc[0]
        star = stars[stars.tic_id == "TIC " + str(sig.tic)].iloc[0]
        checks.append(
            dict(
                tic=s.tic,
                p=s.p,
                h=s.h,
                ppm=s.ppm,
                known_p=star.pl_orbper,
                nominal_tail=norm.sf(sig.z),
                family_bound=min(1, 62 * norm.sf(sig.z)),
                **geometry(s, star),
            )
        )
        subset = visits[visits.targname == s.target].copy()
        assert len(subset) == s.visits
        for k, col in [("left", "v_start_u"), ("right", "v_stop_u")]:
            subset[k] = (
                Time(subset[col].tolist(), format="isot", scale="utc").tdb.jd - 2457000
            )
        subset["file"] = "ch" + subset.obs_id.astype(str) + ".fits"
        clock = (star.pl_orbper, star.pl_tranmid - 2457000, star.pl_trandur)
        for obs in subset.itertuples():
            _, _, _, data = lightcurve(obs, [])
            known = fit(data, clock, star.pl_trandep * 1e4)
            if known:
                controls.append(
                    dict(
                        tic=s.tic,
                        obs=obs.obs_id,
                        expected=star.pl_trandep * 1e4,
                        **known,
                    )
                )
    for key, rows in [("physics", checks), ("controls", controls)]:
        tab = pd.DataFrame(rows)
        print(tab.round(4).to_string(index=False))
        tab.to_csv("coverage35_" + key + ".csv", index=False, float_format="%.12g")


if __name__ == "__main__":
    run()
