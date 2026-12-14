"""Reconstruct the joint line result from the individual wavelength regions."""

from pathlib import Path

import numpy as np
import pandas as pd
from moving669_orders import CORE
from sky42 import ORDERS, clean, sky

BASE = Path(__file__).resolve().parents[1] / "measurements"


def run():
    out = {}
    for key in ["archive", "atmosphere", "orders", "coverage", "test"]:
        file = f"sky42_{key}.csv"
        out[key] = pd.read_csv(file)
        pd.testing.assert_frame_equal(
            out[key], pd.read_csv(BASE / file), rtol=1.0e-5, atol=1.0e-5
        )
    assert out["archive"].query("instrument=='VIRCAM'").nearest_h.item() > 55
    atm = out["atmosphere"]
    assert (
        len(atm) == 2
        and atm.velocity_kms.abs().max() <= 1
        and (atm.on_line < atm.shift_3A).all()
    )
    coverage = out["coverage"]
    d = out["orders"]
    assert d.accepted.eq((d.cc >= 0.45) & (d.maximum < 10)).all()
    tell = sky()
    ids = []
    for record in coverage.itertuples():
        mask = clean(record.mid, tell)
        assert mask.sum() == record.clean and len(mask) == len(CORE)
        assert record.screened == (record.clean >= 180)
        accepted = d[(d.mid == record.mid) & d.accepted]
        assert len(accepted) == record.accepted and record.used == (
            record.accepted >= 40
        )
        if record.used:
            ids.append(set(accepted.koaid))
    common = set.intersection(*ids)
    assert len(common) == 55 and len(ids) == 5
    fits = out["test"]
    assert fits.nights.eq(len(common)).all() and fits.gain.between(0.8, 1.2).all()
    np.testing.assert_allclose(
        fits.model_difference,
        (fits.prediction_ppm - fits.light_ppm) / fits.error_ppm,
        atol=1.0e-7,
    )
    np.testing.assert_allclose(
        fits.error_ppm * abs(fits.gain),
        fits[["formal_ppm", "night_ppm", "season_ppm", "permutation_ppm"]].max(axis=1),
    )
    for key, table in fits.groupby(["rotation", "offset", "case"]):
        subset = table[table.selection.isin([str(m) for m in ORDERS])]
        assert len(subset) == 5 and len(table) == 11
        for row in table[~table.selection.isin(subset.selection)].itertuples():
            a = subset[subset.selection != row.selection.removeprefix("omit")]
            w = a.formal_ppm**-2
            predicted = np.average(a.light_ppm, weights=w * a.gain)
            np.testing.assert_allclose(
                [row.light_ppm, row.gain, row.formal_ppm],
                [predicted, np.average(a.gain, weights=w), 1 / np.sqrt(sum(w))],
                atol=0.0001,
            )
    main = fits.query("selection=='all' and case=='minimum'")
    assert len(main) == 4 and sum(main.model_difference > 3) == 1
    assert (
        fits.query("selection=='omit7132' and case=='minimum'").model_difference.max()
        < 2
    )
    print(
        "Verified masks, spectral coverage, noise estimates and all joint flux reconstructions."
    )


if __name__ == "__main__":
    run()
