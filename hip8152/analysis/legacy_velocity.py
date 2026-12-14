"""Separate instruments, night leverage and the common-host physics of HD 189733."""

import hashlib
from io import StringIO

import numpy as np
import pandas as pd
from astropy.constants import G, M_earth, M_sun, R_earth, R_sun
from legacy_survey import VIZ, datasets, get, raw
from legacy_transit import LEVEL, TIC, TRIAL, B, phase
from survey_test import test

ARC = {
    "sophie": (
        {"-source": "J/A+A/495/959/table1", "-out.max": 5000},
        "6a78ee2a452fdbd3ba3fcae29383a60542f92283114b8a385f7044e5aaa05e18",
    ),
    "tek": (
        {
            "-source": "J/A+A/702/A68/tablea1",
            "-out.max": 5000,
            "Name": "HD189733",
            "-out.all": 1,
        },
        "fa67af5e841037b6ad7d9f87ed8f30850b4c07d041bd12a25ff01f3b93e0d0c1",
    ),
}


def source(key):
    params, digest = ARC[key]
    get({key: (VIZ, params)})
    rows = [
        s for s in (raw / key).read_text().splitlines() if s and not s.startswith("#")
    ]
    assert hashlib.sha256("\n".join(sorted(rows)).encode()).hexdigest() == digest
    d = pd.read_csv(StringIO("\n".join(rows)), sep="\t", skiprows=[1, 2]).sort_values(
        "BJD"
    )
    assert not d.BJD.duplicated().any()
    d["t"] = d.BJD - 2457000
    d["night"] = np.floor(d.BJD + 0.5).astype(int)
    if key == "sophie":
        assert len(d) == 33
        d["RVel"] = d.HRV * 1000
        d["e_RVel"] = d.e_HRV * 1000
        d["Inst"] = "SOPHIE"
    else:
        assert len(d) == 128 and d.Name.str.strip().eq("HD189733").all()
        assert (
            abs(d.RAJ2000 - 300.1821).max() < 0.001
            and abs(d.DEJ2000 - 22.7108).max() < 0.001
        )
        # The VizieR labels say km/s. The numeric scale is checked below
        # against the matching CLS amplitudes and known hot Jupiter.
        d["RVel"] = d.RVcor
        d["e_RVel"] = d.e_RVcor
        d["Inst"] = np.where(d.BJD < 2453234, "k", "j")
    assert (d.e_RVel > 0).all() and np.isfinite(d.RVel + d.e_RVel).all()
    return d


def balanced(d):
    # A common noise unit per night, distributed across all of its
    # exposures. Keep individual times for both short-period terms.
    n = d.groupby("night").BJD.transform("size").to_numpy()
    t = d.t.to_numpy()
    x = np.column_stack(
        [pd.get_dummies(d.Inst, dtype=float).values, (t - t.mean()) / 365.25]
    )
    for p, e, _ in [B, TRIAL]:
        a = (t - e) * 2 * np.pi / p
        x = np.column_stack([x, -np.sin(a), np.cos(a)])
    y = d.RVel.to_numpy()

    def solve(idx):
        w = 1 / np.sqrt(n[idx])
        return np.linalg.lstsq(x[idx] * w[:, None], y[idx] * w, rcond=None)[0]

    result = solve(np.ones(len(n), bool))
    leave = np.array([solve(d.night != night)[-2] for night in d.night.unique()])
    return {
        "b_amplitude": np.linalg.norm(result[-4:-2]),
        "balanced_ms": result[-2],
        "cos_ms": result[-1],
        "jackknife_ms": np.std(leave) * np.sqrt(len(leave) - 1),
        "minimum": leave.min(),
        "maximum": leave.max(),
    }


def trial(label, d):
    d = d.sort_values("BJD")
    info = {"tic": TIC, "period": TRIAL[0], "epoch": TRIAL[1]}
    a = test(info, d, [B[0]])
    return dict(
        sample=label,
        **{k: a[k] for k in ["visits", "nights", "K_ms", "cluster_ms", "tail"]},
        **balanced(d),
    )


def physical(k):
    # Circular, central, dark and undiluted. M and R from the Kokori row
    # of the NASA archive, included in the linked stellar assumptions.
    m = 0.806 * M_sun.value
    r = 0.756 * R_sun.value
    p = TRIAL[0] * 86400
    a = (G.value * m * (p / (2 * np.pi)) ** 2) ** (1 / 3)
    radius = r * np.sqrt(LEVEL * 1e-6)
    mass = k * (m**2 * p / (2 * np.pi * G.value)) ** (1 / 3)
    return {
        "K_ms": k,
        "radius_earth": radius / R_earth.value,
        "mass_earth": mass / M_earth.value,
        "density_g_cm3": mass / (4 * np.pi / 3 * radius**3) / 1000,
        "central_hours": p / 3600 / np.pi * np.arcsin((r + radius) / a),
    }


def run():
    cls = datasets("cls34")[2].query("host=='189733'").sort_values("BJD")
    tek = source("tek")
    other = source("sophie")
    dist = abs(tek.BJD.to_numpy()[:, None] - cls.BJD.to_numpy()) * 86400
    # Match one-to-one using isolated exposures, including full velocity span.
    ok = (dist.min(axis=1) < 1) & (cls.night.to_numpy()[dist.argmin(axis=1)] != 2453969)
    left = cls.iloc[dist.argmin(axis=1)[ok]].RVel.to_numpy()
    right = tek.RV.to_numpy()[ok]
    assert ok.sum() >= 15 and np.corrcoef(left, right)[0, 1] > 0.95
    assert 0.8 < np.std(right) / np.std(left) < 1.2
    new = tek[~tek.night.isin(cls.night)]
    assert len(new) == 10 and new.night.nunique() == 10
    flag = tek.RVflag.str.strip() == "0.0"
    # Five of the ten additional nights lack a Keck exposure identifier.
    # Keep the full fit diagnostic separate from the identified subset.
    masks = {
        "CLS": cls,
        "CLS_no_dense": cls[cls.night != 2453969],
        "CLS_out": cls[abs(phase(cls.t, B)) > 1.6],
        "CLS_late": cls[cls.Inst == "j"],
        "CLS_late_no_dense": cls[(cls.Inst == "j") & (cls.night != 2453969)],
        "Teklu_identified": tek[flag],
        "Teklu_extra_diagnostic": new,
        "SOPHIE": other,
        "SOPHIE_out": other[abs(phase(other.t, B)) > 1.6],
    }
    table = pd.DataFrame([trial(label, d) for label, d in masks.items()])
    print(
        "Scale check",
        sum(ok),
        np.std(right) / np.std(left),
        np.corrcoef(left, right)[0, 1],
    )
    print(table.round(4).to_string(index=False))
    table.to_csv("legacy34_velocity.csv", index=False, float_format="%.12g")
    phys = pd.DataFrame(
        [physical(k) for k in [table.iloc[0].K_ms, table.iloc[1].balanced_ms, 1.0]]
    )
    print(phys.round(3))
    phys.to_csv("legacy34_physical.csv", index=False, float_format="%.12g")


if __name__ == "__main__":
    run()
