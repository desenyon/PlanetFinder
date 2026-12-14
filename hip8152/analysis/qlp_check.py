"""Compare independent reductions of the same TESS exposures at fixed timing."""

from pathlib import Path
import pandas as pd
import numpy as np
from astropy.io import fits
from checks import measure, stats, hip


def load(field):
    blocks = []
    for path in sorted(Path("raw").glob("hlsp_qlp*164767175*fits")):
        with fits.open(path) as f:
            assert f[0].header["TICID"] == 164767175
            d = f[1].data
            column = field if field in d.names else field.replace("KSPSAP_", "DET_")
            y = d[column].astype(float)
            t = d["TIME"].astype(float)
            ok = (d["QUALITY"] == 0) & np.isfinite(y + t) & (y > 0)
            blocks.append((f[0].header["SECTOR"], t[ok], y[ok] / np.median(y[ok])))
    return blocks


def check(field):
    blocks = load(field)
    p, e, h = hip["short"]
    obs = measure(blocks, hip, "short")
    shifts = np.linspace(1.5 * h, p * 24 - 1.5 * h, 501)
    ctr = [measure(blocks, hip, "short", s) for s in shifts]
    out = []
    for s in [0, *[row[0] for row in blocks]]:

        def selected(a):
            return a[a[:, 0] == s] if s else a

        vals = np.array([stats(selected(a)) for a in ctr])
        scale = np.nanstd(vals[:, 0] / vals[:, 1], ddof=1)
        a = selected(obs)
        dep, formal, cluster = stats(a)
        out.append(
            dict(
                field=field,
                sector=s,
                events=len(a),
                depth_ppm=dep,
                error_ppm=max(formal * max(1.0, scale), cluster),
                shift_scatter=scale,
            )
        )
    return out


if __name__ == "__main__":
    out = []
    for field in ["KSPSAP_FLUX", "KSPSAP_FLUX_SML", "KSPSAP_FLUX_LAG"]:
        out.extend(check(field))
    a = pd.DataFrame(out)
    print(a.round(2).to_string(index=False))
    a.to_csv("qlp_check.csv", index=False, float_format="%.5f")
