"""Fit the two fixed orbital clocks to the actual Gaia RVS line shifts."""

import numpy as np
import pandas as pd
from epoch_spectra import WAVE, inject, velocity
from gaia669 import read
from gaia669_fetch import HOST
from gaia_tracks import CALCIUM, groups
from independent_flux import btjd
from rave_lines import C, air
from toi669_rv import curves


def observations():
    d, ref = [
        read(k).sort_values("transit_id").reset_index(drop=True) for k in ("rvs", "rv")
    ]
    assert d.source_id.eq(HOST).all() and ref.source_id.eq(HOST).all()
    assert len(ref) == 27 and d.transit_id.is_unique and ref.rv_validity_flag.all()
    assert not d.is_contaminated.any()
    assert np.array_equal(d.transit_id, ref.transit_id)
    assert abs(d.obs_time_rv - ref.obs_time_rv).max() * 86400 < 0.001
    ref["t"] = btjd(d.obs_time_rv, "TCB")
    assert np.all(np.diff(ref.t) > 0)
    f = np.stack(d.flux).astype(float)
    s = np.stack(d.flux_error).astype(float)
    assert f.shape == s.shape == (27, 961)
    rest = air(10 * WAVE / (1 + np.median(ref.radial_velocity) / C))
    centers = np.interp(CALCIUM, rest, WAVE)
    avg = np.nanmedian(f, axis=0)
    for center in centers:
        j = np.where(abs(WAVE - center) < 0.42)[0]
        assert abs(WAVE[j[avg[j].argmin()]] - center) < 0.055
    return ref, f, s, centers, d.deblended_ccds.to_numpy() == 0


def solve(d, y, err, x):
    w = x / err[:, None]
    op = np.linalg.pinv(w) / err[None, :]
    beta = op @ y
    scale = max(1, np.sqrt(np.sum(((y - x @ beta) / err) ** 2) / (len(y) - x.shape[1])))
    formal = np.linalg.norm(op * err, axis=1) * scale
    group = groups(d.t.to_numpy())
    draws = []
    for j in np.unique(group):
        keep = group != j
        draws.append(np.linalg.lstsq(w[keep], (y / err)[keep], rcond=None)[0])
    jk = np.std(draws, axis=0) * np.sqrt(len(draws) - 1)
    return beta, formal, jk, op, len(draws)


def run():
    d, f, s, _, ok = observations()
    base, z, _ = curves(d)
    design = np.column_stack([base, z])
    rows = []
    for label, mask in [("all", np.ones(len(d), bool)), ("clean", ok)]:
        obs = d[mask]
        flux = f[mask]
        sigma = s[mask]
        x = design[mask]
        for method in ["catalog", "smooth", "cubic"]:

            def paired(delta, method=method, flux=flux, sigma=sigma):
                if method == "catalog":
                    return delta
                return (
                    velocity(inject(flux, delta), sigma, method)[0]
                    - velocity(inject(flux, -delta), sigma, method)[0]
                ) / 2

            if method == "catalog":
                y = obs.radial_velocity.to_numpy(dtype=float) * 1000
                err = obs.radial_velocity_error.to_numpy(dtype=float) * 1000
            else:
                y, err, _, _ = velocity(flux, sigma, method)
            cal = np.column_stack(
                [x[:, 0]] + [paired(400 * c) / 400 for c in x[:, 1:].T]
            )
            b, formal, jk, op, n = solve(obs, y, err, cal)
            for clock, j, injected in [("b", 2, 4.26), ("c", 4, 2.711)]:
                recovery = op @ paired(injected * x[:, j]) / injected
                rows.append(
                    {
                        "sample": label,
                        "method": method,
                        "clock": clock,
                        "visits": len(y),
                        "groups": n,
                        "amplitude_ms": b[j],
                        "formal_ms": formal[j],
                        "group_jk_ms": jk[j],
                        "error_ms": max(formal[j], jk[j]),
                        "injected_ms": injected,
                        "gain": recovery[j],
                        "leakage": recovery[6 - j],
                    }
                )
    a = pd.DataFrame(rows)
    print(a.round(4).to_string(index=False))
    a.to_csv("gaia669_orbit.csv", index=False, float_format="%.10g")


if __name__ == "__main__":
    run()
