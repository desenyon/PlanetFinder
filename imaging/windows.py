"""Check Gaia's two-dimensional CCD windows and inject synthetic companions."""

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.ndimage import shift
from scipy.signal import fftconvolve

from imaging.profiles import SID

WORK = Path(__file__).resolve().parents[1] / "data/imaging"
PITCH = np.array([58.93, 176.79])  # mas, along and across scan
LAGS = np.indices((35, 23)) - np.array([17, 11])[:, None, None]
RADIUS = np.hypot(*(LAGS * PITCH[:, None, None]))
# Include one member of each symmetric pair.
USE = (
    ((LAGS[0] > 0) | ((LAGS[0] == 0) & (LAGS[1] > 0)))
    & (RADIUS >= 150)
    & (RADIUS <= 750)
)


def extract(row):
    frames = []
    for j in range(2, 10):
        if (row.n_samp_al[j], row.n_samp_ac[j]) != (18, 12):
            continue
        if row.gates[j] or row.ccd_proc_flags[j] or row.ccd_proc_flags[j + 10]:
            continue
        image = np.asarray(row.af19_samples[j - 1], float).reshape(18, 12)
        image = image - 4.42 * row.background[j]
        if not np.isfinite(image).all():
            continue
        y, x = np.unravel_index(image.argmax(), image.shape)
        if 5 <= y <= 12 and 3 <= x <= 8:
            frames.append(image)
    return np.asarray(frames)


def observations():
    data = pd.read_parquet(WORK / "raw/field.parquet", filters=[("g_class", "=", 0)])
    cat = pd.read_csv(WORK / "raw/controls.csv")
    data = data.merge(cat, on="source_id", validate="many_to_one").sort_values(
        "transit_id"
    )
    controls = data.query(
        "source_id != @SID and ruwe < 1.25 and ipd_frac_multi_peak == 0 and 12 < phot_g_mean_mag < 16 and 0.3 < bp_rp < 1.5"
    )
    refs = {}
    for row in controls.itertuples():
        if row.source_id not in refs:
            stack = extract(row)
            if len(stack) >= 6:
                refs[row.source_id] = profile(stack)
    target = data[data.source_id == SID]
    if len(target) != 1:
        raise ValueError("Expected one two-dimensional target visit")
    row = target.iloc[0]
    frames = extract(row)
    if len(frames) != 8 or len(refs) < 20:
        raise ValueError("Insufficient clean Gaia frames or reference stars")
    return row, frames, np.stack(list(refs.values()))


def profile(stack):
    """No resampling of observed images. Median normalized autocorrelation over CCDs."""
    ac = fftconvolve(stack, stack[..., ::-1, ::-1], axes=(-2, -1))
    ac = ac[..., USE] / ac[..., 17, 11, None]
    return np.median(ac, axis=-2)


def score(profiles, refs):
    center = np.median(refs, axis=0)
    scale = 1.4826 * np.median(abs(refs - center), axis=0)
    return ((profiles - center) / np.maximum(scale, 1e-6)).max(axis=-1)


def scan(frames, refs, angles=72):
    target = score(profile(frames), refs)
    scores = np.array(
        [score(row, np.delete(refs, j, axis=0)) for j, row in enumerate(refs)]
    )
    print(
        "target",
        target,
        "controls",
        len(scores),
        "at least as high",
        sum(scores >= target),
        "threshold",
        scores.max(),
    )
    theta = np.arange(angles) * 2 * np.pi / angles
    grid = []
    for separation in [100, 150, 200, 250, 300, 350, 400, 450, 500, 600, 700]:
        offsets = separation * np.column_stack([np.cos(theta), np.sin(theta)]) / PITCH
        # Shift a copy of the observed source. Flux outside each window is lost.
        copies = np.stack(
            [
                shift(frames, (0, *offset), order=1, mode="grid-constant")
                for offset in offsets
            ]
        )
        for dm in np.arange(0, 6.01, 0.25):
            models = frames + copies * 10 ** (-0.4 * dm)
            hits = score(profile(models), refs) > scores.max()
            grid.append((separation, dm, hits.sum(), angles))
    return pd.DataFrame(grid, columns=["mas", "delta_g", "hits", "angles"])


if __name__ == "__main__":
    row, frames, refs = observations()
    print(
        "transit",
        row.transit_id,
        "peaks (electrons before sky subtraction)",
        [round(frame.max()) for frame in row.af19_samples[1:9]],
    )
    grid = scan(frames, refs)
    grid.to_csv(WORK / "windows.csv", index=False)
    print(grid.query("hits >= .95*angles").groupby("mas").delta_g.max())
