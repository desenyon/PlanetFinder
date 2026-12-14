"""Test the four predeclared blend predictions with one contribution per night."""

from pathlib import Path

import numpy as np
import pandas as pd
from moving669_external import broaden
from moving669_orders import CORE, DX, FULL, project
from moving669_recovery import ratio
from moving669_red import apply, summarize
from moving669_scan import tracks
from scipy.interpolate import CubicSpline
from sky42_orders import collect, inject

BASE = Path(__file__).resolve().parents[1] / "measurements"


def terms(base, raised, pattern, mask):
    # Compute the derivatives on the regular grid, before masking.
    p = np.median(base, axis=0)
    g = np.gradient(p, DX)
    u = CORE / 1200
    design = np.column_stack(
        [np.ones(len(u)), u, u**2, p, p * u, p * u * u, g, u * g, np.gradient(g, DX)]
    )
    q = np.linalg.qr(design[mask])[0]
    diffs = project((base - p)[:, mask], q)
    sd = 1.4826 * np.median(abs(diffs), axis=1)
    w = sd**-2
    valid = abs(diffs) < 5 * sd[:, None]
    arrays = [apply(x[:, mask], q, valid, w) for x in (base, raised, pattern)]
    cross = (arrays[0] * w[:, None]) @ arrays[2].T
    return [a * np.sqrt(w[:, None]) for a in arrays], cross


def test(visits, bands):
    ids = sorted(set.intersection(*(set(a[0]) for a in bands.values())))
    frame = visits.iloc[ids]
    t, block = frame.t.to_numpy(), frame.block.to_numpy()
    assert frame.night.is_unique and len(t) >= 40
    print("Shared visits", len(t), flush=True)
    candidates = pd.read_csv(BASE / "moving669_rotating_eclipse.csv").query(
        "line_ok and regime=='expanded' and total_loss<=9"
    )
    assert len(candidates) == 4
    rows = []
    for r in candidates.itertuples():
        for label, ppm, sign in [
            ("minimum", r.low_ppm, 1),
            ("fit", r.ppm, 1),
            ("reverse", r.low_ppm, -1),
        ]:
            vel = tracks(t, np.array([[1, sign * r.K_kms, r.offset_kms]]))[0]
            parts = {}
            for mid, (available, guide, model, mask) in bands.items():
                group = {k: available[k] for k in ids}
                base = np.stack([v[0] for v in group.values()])
                source = CubicSpline(FULL, broaden(model, r.rotation_kms))
                color = ratio(mid, 3700)
                added = inject(group, mid, vel, source, color, ppm * 1e-6, guide, mask)
                pattern = source(CORE - vel[:, None]) * color
                parts[mid] = terms(base, added, pattern, mask)
            groups = {"all": list(parts)}
            groups.update({str(mid): [mid] for mid in parts})
            groups.update(
                {f"omit{mid}": [m for m in parts if m != mid] for mid in parts}
            )
            for key, indices in groups.items():
                arrays, cross = zip(*(parts[i] for i in indices))
                total = [np.hstack(v) for v in zip(*arrays)]
                out = summarize(
                    *total, np.ones(len(t)), block, ppm * 1e-6, cross=sum(cross)
                )
                rows.append(
                    dict(
                        rotation=r.rotation_kms,
                        offset=r.offset_kms,
                        case=label,
                        selection=key,
                        prediction_ppm=ppm,
                        **out,
                    )
                )
            print(r.rotation_kms, r.offset_kms, label, flush=True)
    return pd.DataFrame(rows)


if __name__ == "__main__":
    result = test(*collect())
    result.to_csv("sky42_test.csv", index=False, float_format="%.10g")
    print(
        result.query("selection=='all'")[
            [
                "rotation",
                "offset",
                "case",
                "prediction_ppm",
                "gain",
                "light_ppm",
                "error_ppm",
                "model_difference",
            ]
        ]
        .round(3)
        .to_string(index=False)
    )
