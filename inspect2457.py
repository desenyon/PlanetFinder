import numpy as np
import pandas as pd
from scipy.signal import find_peaks

from hunt3 import load3
from inspect_lc import phase
from sector110 import TIC, E, P, cats, image_curve


def unmask():
    saved = cats()[TIC]
    cats()[TIC] = []
    obs = [load3(TIC, s) for s in [32, 98, 106, 109]] + [image_curve()]
    cats()[TIC] = saved
    return obs


if __name__ == "__main__":
    for s, t, y, sig in unmask():
        c = abs(y) < 8 * sig
        t, y = t[c], y[c]
        d = (
            pd.Series(y, index=pd.to_timedelta(t, unit="D"))
            .rolling("90min", center=True, min_periods=20)
            .mean()
            .values
        )
        peaks = find_peaks(-np.nan_to_num(d), distance=180, height=850)[0]
        print(
            s,
            round(t.min(), 2),
            round(t.max(), 2),
            [
                (
                    round(float(t[j]), 4),
                    round(-d[j]),
                    round(float(phase(t[j], P, E)), 3),
                    round(float(phase(t[j], 14.199354, 2175.255)), 3),
                )
                for j in sorted(peaks, key=lambda j: d[j])[:7]
            ],
        )
