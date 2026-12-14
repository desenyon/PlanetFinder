"""HD 73583 signed independent spectroscopy and physical checks on selected clocks."""

import re
import subprocess

import numpy as np
import pandas as pd
from astropy.constants import G, M_earth, M_sun, R_earth, R_sun
from coverage35_inputs import catalogs, eclipse_windows
from survey_test import test
from toi669_inputs import check, raw

TIC = 101011575
REF = {
    "file": "2112.13448.pdf",
    "url": "https://arxiv.org/pdf/2112.13448",
    "sha256": "c63b89b18db859f9f78dbaa9c1afd703e9b6e6ec57ebe61be58c6176ee9df879",
}


def table():
    check(REF)
    text = subprocess.check_output(
        ["pdftotext", "-layout", str(raw / REF["file"]), "-"], text=True
    )
    appendix = text.split("Table 15. RVs from the different spectrographs")[1]
    rows = re.findall(
        r"^\s*(245\d{4}\.\d+)\s+([-\d.]+)\s+([\d.]+)\s+(iSHELL|PFS|HIRES)\s*$",
        appendix,
        re.MULTILINE,
    )
    v = pd.DataFrame(rows, columns=["BJD", "RVel", "e_RVel", "Inst"])
    for k in ["BJD", "RVel", "e_RVel"]:
        v[k] = v[k].astype(float)
    assert v.BJD.is_unique and (v.e_RVel > 0).all()
    print(v.Inst.value_counts().to_dict())
    v["t"] = v.BJD - 2457000
    v["night"] = np.floor(v.BJD).astype(int)
    return v.sort_values("BJD")


def run():
    x, ns, _, _ = catalogs()
    planets = pd.read_csv(raw / "duration35")
    planets["tic"] = pd.to_numeric(
        planets.tic_id.str.extract(r"TIC\s*(\d+)")[0], errors="coerce"
    )
    sig = pd.read_csv("spec38_predictions.csv").query("tic==@TIC").iloc[0]
    known = ns[ns.tic == TIC]
    d = table()
    for p, e, h, offset in eclipse_windows(x, planets, TIC):
        for f in [0.0, offset]:
            d = d[abs((d.t - e - f * p + p / 2) % p - p / 2) * 24 > h / 2 + 0.4]
    rows = []
    for label, rotation in [
        ("orbits", []),
        ("rotation", [12.2]),
        ("harmonic", [12.2, 6.1]),
    ]:
        for omit in ["none", "iSHELL", "PFS", "HIRES"]:
            data = d[d.Inst != omit]
            orbits = known.pl_orbper.tolist() + rotation
            info = {
                "tic": TIC,
                "body": "prediction",
                "model": label,
                "omit": omit,
                "period": sig.period,
                "epoch": sig.t0,
            }
            rows.append(test(info, data, orbits))
            if omit == "none":
                for planet in known.itertuples():
                    info = {
                        "tic": TIC,
                        "body": planet.pl_name,
                        "model": label,
                        "omit": "none",
                        "period": planet.pl_orbper,
                        "epoch": planet.pl_tranmid - 2457000,
                    }
                    rows.append(
                        test(info, data, [p for p in orbits if p != planet.pl_orbper])
                    )
    results = pd.DataFrame(rows)
    results.to_csv("spec38_external.csv", index=False, float_format="%.12g")
    print(
        results.query("omit=='none'")[
            [
                "body",
                "model",
                "nights",
                "visits",
                "K_ms",
                "cluster_ms",
                "K_cos_ms",
                "tail",
            ]
        ]
        .round(3)
        .to_string(index=False)
    )
    # Table 3 and section 4.2 of Barragan et al. 2022, arXiv:2110.13069.
    m, r = 0.727 * M_sun.value, 0.693 * R_sun.value
    period = sig.period * 86400
    ratio = np.sqrt(sig.depth)
    semimajor = (G.value * m * (period / (2 * np.pi)) ** 2) ** (1 / 3)
    radius = ratio * r
    circular_hours = period / np.pi * np.arcsin((1 + ratio) * r / semimajor) / 3600
    harps = (
        pd.read_csv("spec38_screen.csv")
        .query("tic==@TIC and sample=='primary' and not equal_nights")
        .iloc[0]
    )
    mass = harps.K_ms * (period / (2 * np.pi * G.value)) ** (1 / 3) * m ** (2 / 3)
    density = mass / (4 * np.pi * radius**3 / 3) / 1000
    physical = pd.DataFrame(
        [
            {
                "tic": TIC,
                "K_ms": harps.K_ms,
                "radius_earth": radius / R_earth.value,
                "mass_earth": mass / M_earth.value,
                "density_cgs": density,
                "circular_h": circular_hours,
                "template_h": sig.duration_h,
            }
        ]
    )
    print(physical.round(3).to_string(index=False))
    physical.to_csv("spec38_physical.csv", index=False, float_format="%.12g")


if __name__ == "__main__":
    run()
