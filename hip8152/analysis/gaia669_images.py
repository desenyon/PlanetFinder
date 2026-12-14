"""Apply the HIP 8152 companion grid to Gaia DR4 Class 0 images of TOI-669."""

import numpy as np
import pandas as pd
from gaia669_fetch import HOST, fetch
from gaia_scan import sweep
from gaia_windows import windows_for
from toi669_inputs import raw


def selected():
    images = pd.read_parquet(raw / "gaia669_img.parquet").sort_values("transit_id")
    astro = pd.read_parquet(raw / "gaia669_ast.parquet").sort_values("transit_id")
    for d in [images, astro]:
        assert len(d) == 62 and d.transit_id.is_unique and d.source_id.eq(HOST).all()
    np.testing.assert_array_equal(images.transit_id, astro.transit_id)
    use = images.g_class.eq(0)
    good = images[use].copy()
    # Avoid counting adjacent records within one physical crossing twice.
    sec = (good.transit_id.to_numpy() >> 17) * 0.0002048
    take = good.index[np.r_[True, np.diff(sec) > 5]]
    good = good.loc[take].reset_index(drop=True)
    ast = astro.set_index("transit_id").loc[good.transit_id].reset_index()
    print("Class 0 records", sum(use), "distinct", len(good))
    return windows_for(good, ast)


if __name__ == "__main__":
    fetch("gaia669_images.tsv")
    d, info = selected()
    peaks, recovery = sweep(d, levels=[409, 484, 1000, 3000, 10000])
    for key, a in [
        ("geometry", pd.DataFrame([info])),
        ("peaks", peaks),
        ("recovery", recovery),
    ]:
        print(a.round(4).to_string(index=False))
        a.to_csv("gaia669_image_" + key + ".csv", index=False, float_format="%.9g")
