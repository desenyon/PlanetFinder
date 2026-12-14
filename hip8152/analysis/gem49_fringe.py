"""Search the entire annulus in each Gemini arm and night before comparing epochs."""

import numpy as np
import pandas as pd
from astropy.time import Time
from extra669_ir import btjd
from gemini_fringe import GRID, SIZE, Q, X, Y, normalize, scatter, transform
from nirc2_gaia import BASE, change
from retrieve import raw
from scipy.fft import fftshift
from scipy.ndimage import map_coordinates
from toi669_inputs import CLOCK
from toi707_events import dt
from vista46_inputs import KECK

PPM = [484, 1000, 4000, 6000, 10000, 40000]
SCALE = {"b": SIZE[562], "r": SIZE[832]}


def maps(g):
    """Split by alternating complete cubes, or alternate frames for a single control."""
    split = []
    for p in g.sort_values("seq").file:
        with np.load((raw / p).with_suffix(".npz")) as d:
            split.append(d["split"])
    if len(split) == 1:
        parts = split[0]
    else:
        parts = [np.mean(split[k::2], axis=(0, 1)) for k in (0, 1)]
    result = []
    for half in parts:
        res, visibility, weight = normalize(fftshift(half))
        result.append((transform(res, weight), visibility, weight))
    return result


def ring(radius, scale):
    return (abs(Q * scale - radius) <= 0.025) & ((Y > 0) | ((Y == 0) & (X > 0)))


def standard(parts, mask):
    planes = []
    widths = []
    for image, *_ in parts:
        x = image[mask]
        widths.append(scatter(x))
        planes.append((image - np.median(x)) / widths[-1])
    return np.array(planes), np.array(widths)


def consensus(values):
    return np.minimum(values[0], values[1])


def rotated(values, mask):
    shifts = GRID[mask][None, :] * np.exp(1j * np.deg2rad(np.arange(1, 180))[:, None])
    # Nearest pixel keeps the sampled noise amplitude intact.
    shifted = map_coordinates(
        values[1], [128 + shifts.imag, 128 + shifts.real], order=0
    )
    return np.minimum(values[0][mask], shifted).max(axis=1)


def score(parts, controls, radius, scale):
    mask = ring(radius, scale)
    z, width = standard(parts, mask)
    both = consensus(z)[mask]
    loc = GRID[mask][np.argmax(both)]
    turn = rotated(z, mask)
    other = [consensus(standard(c, mask)[0])[mask].max() for c in controls]
    limit = max(5, np.quantile(turn, 0.99), max(other))
    rec = {
        "radius_as": radius,
        "scale_as": scale,
        "dx": int(loc.real),
        "dy": int(loc.imag),
        "measured_as": abs(loc) * scale,
        "score": both.max(),
        "cutoff": limit,
        "pass_both": both.max() > limit,
        "stars": len(other),
        "control_max": max(other),
        "rot99": np.quantile(turn, 0.99),
        "rot_ge": sum(turn >= both.max()),
        "pixels": mask.sum(),
    }
    return rec, (mask, z[:, mask], width, limit)


def inject(parts, setup, radius, scale):
    mask, original, width, limit = setup
    axis = GRID[mask]
    passed = np.zeros((2, len(PPM)), int)
    for theta in np.arange(0, 180, 5):
        loc = radius / scale * np.exp(1j * np.deg2rad(theta))
        fringe = 2 * np.cos(2 * np.pi * (X * loc.real + Y * loc.imag) / 256)
        response = (
            np.stack(
                [
                    transform(visibility * fringe, weight)[mask]
                    for _, visibility, weight in parts
                ]
            )
            / width[:, None]
        )
        dist = np.minimum(abs(loc - axis), abs(loc + axis))
        for i, factor in enumerate([1, 0.5]):
            trial = original[:, :, None] + response[:, :, None] * (
                np.asarray(PPM) * 1e-6 * factor
            )
            both = consensus(trial)
            index = np.argmax(both, axis=0)
            passed[i] += (dist[index] <= 2) & (both.max(axis=0) > limit)
    return {
        f"{tag}_{p}": passed[i, k]
        for i, tag in enumerate(["ideal", "half"])
        for k, p in enumerate(PPM)
    }


def run():
    data = pd.read_csv("gem49_epochs.csv")
    peak = pd.read_csv(BASE / "nirc2_gaia.csv").query("model=='comoving'").iloc[0]
    common = np.array([peak.east_mas, peak.north_mas])
    output = []
    recovery = []
    for (night, arm), g in data.groupby(["night", "arm"]):
        target = g[g.star.isin(["124573851", "TOI669"])]
        assert (
            len(target) == 5
            and target.band.nunique() == 1
            and not target.at_ceiling.any()
        )
        band = target.band.iloc[0]
        compare = g[(g.band == band) & g.star.str.startswith("HR") & g.at_ceiling.eq(0)]
        controls = [maps(c) for _, c in compare.groupby("star")]
        parts = maps(target)
        times = (
            target.mjd.values + target.frames.values * target.seconds.values / 172800
        )
        gap = dt(btjd(times), CLOCK["c"])
        delta = change(Time(times, scale="utc", format="mjd"), KECK).mean(axis=0)
        meta = {"night": night, "arm": arm, "band": band, "nearest_h": min(abs(gap))}
        radii = {
            "common": np.linalg.norm(common) / 1000,
            "distant": np.linalg.norm(common + delta) / 1000,
            "50mas": 0.05,
            "100mas": 0.10,
            "200mas": 0.20,
        }
        for model, radius in radii.items():
            for factor in [1, 0.97, 1.03] if model in ("common", "distant") else [1]:
                scale = SCALE[arm] * factor
                result, setup = score(parts, controls, radius, scale)
                output.append(dict(**meta, model=model, scale_factor=factor, **result))
                if factor == 1:
                    recovered = inject(parts, setup, radius, scale)
                    recovery.append(dict(**meta, model=model, trials=36, **recovered))
        print(night, arm, band, len(controls), flush=True)
    pd.DataFrame(output).to_csv("gem49_scores.csv", index=False, float_format="%.10g")
    pd.DataFrame(recovery).to_csv(
        "gem49_recovery.csv", index=False, float_format="%.10g"
    )


if __name__ == "__main__":
    run()
