"""Explore stellar companions to KIC 9412623 with Gaia DR4 and APOGEE DR17.

Screen fixed orbits against a five-parameter astrometric fit and
a constant velocity. This sensitivity grid is not a posterior distribution.
"""
import argparse
from pathlib import Path
import tempfile

import numpy as np
import pandas as pd
import requests
from scipy.optimize import brentq
from astropy.constants import GM_sun, GM_jup
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time
from astropy.utils import iers

SID = 2080067440445173760
APID = "2M19404209+4555512"
GAIA = ("https://cdn.gea.esac.esa.int/Gaia/gdr4/Golden_sample/"
        "EpochAstrometryGoldenSample/data/region=32123/sector_001/"
        "EpochAstrometryGoldenSample_32123_001_007.parquet")
VIZIER = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
PARALLAX = 0.801719
MASS = 1.41
J2010 = 2455197.5


def fetch_gaia(path):
    """Read row group zero and the footer of the DR4 file, then keep one star."""
    import pyarrow.parquet as pq
    from pyarrow.compute import equal

    size = 307497224
    stop = 133008898
    chunk = 12_000_000
    ranges = [(start, min(stop, start + chunk)) for start in range(4, stop, chunk)]
    with tempfile.TemporaryFile() as tmp:
        tmp.write(b"PAR1")
        for left, right in ranges + [(size - 65536, size)]:
            headers = {"Range": f"bytes={left}-{right-1}", "Accept-Encoding": "identity"}
            with requests.get(GAIA, headers=headers, timeout=120, stream=True) as r:
                r.raise_for_status()
                if r.headers.get("Content-Range") != f"bytes {left}-{right-1}/{size}":
                    raise ValueError("ESA file layout or server range support changed")
                tmp.seek(left)
                if tmp.write(r.content) != right - left:
                    raise ValueError("Truncated ESA data")
        table = pq.ParquetFile(tmp).read_row_group(0)
        subset = table.filter(equal(table["source_id"], SID))
        if len(subset) != 84:
            raise ValueError("Unexpected Gaia selection")
        pq.write_table(subset, path)


def fetch_rv(path):
    params = {"-source": "III/286/allvis", "APOGEE": APID,
              "-out": "Visit,APOGEE,JD,SNR,SFlag,VHelio,e_RV"}
    r = requests.get(VIZIER, params=params, timeout=90)
    r.raise_for_status()
    if "Visit\tAPOGEE" not in r.text or APID not in r.text:
        raise ValueError("Unexpected VizieR response")
    path.write_bytes(r.content)


def astrometry(path):
    a = pd.read_parquet(path)
    if set(a.source_id) != {SID} or not a.transit_id.is_unique:
        raise ValueError("Expected only KIC 9412623 and unique Gaia visits")
    used = np.stack(a.used_by_agis_al)

    def field(key):
        v = a[key].to_numpy()
        return np.stack(v) if v.dtype == object else v[:, None]

    time = (field("obs_time_tcb") + field("obs_time_bary_corr")) / 8.64e13
    t = time / 365.25 - 7.5
    angle = np.radians(field("scan_pos_angle"))
    s, c = np.sin(angle), np.cos(angle)
    par = np.broadcast_to(field("parallax_factor_al"), used.shape)
    x = np.stack([s, c, par, t*s, t*c], axis=-1)
    y = field("centroid_pos_al")
    err = field("centroid_pos_error_al")
    # Check individual CCD measurements against the published single-star fit.
    z = x[used] / err[used, None]
    fit = np.linalg.lstsq(z, y[used] / err[used], rcond=None)[0]
    print("CCD count, parallax, proper motion", used.sum(), fit[2:])
    if abs(fit[2] - PARALLAX) > .01:
        raise ValueError("Fit does not reproduce Gaia parallax")

    # Average each crossing before testing orbits. Include a systematic floor.
    good = used.any(axis=1)
    w = np.where(used, err, np.inf)**-2
    sums = w.sum(axis=1)[good]

    def average(v):
        return (w * np.where(used, v, 0)).sum(axis=1)[good] / sums

    design = np.column_stack([average(col) for col in x.transpose(2, 0, 1)])
    dates = Time(J2010 + average(time), format="jd", scale="tcb").tdb.jd
    return dates, design, average(y), np.sqrt(1/sums + .05**2)


def velocities(path):
    # The VizieR TSV contains unit and ruler rows after the field names.
    a = pd.read_csv(path, sep="\t", comment="#", dtype=str)
    a = a[a.Visit.str.startswith("apogee.", na=False)].copy()
    a = a.rename(columns=dict(Visit="visit_id", APOGEE="apogee_id", SFlag="starflag",
                              SNR="snr", JD="jd", VHelio="vhelio", e_RV="vrelerr"))
    a["apogee_id"] = a.apogee_id.str.strip()
    for col in ("jd", "snr", "starflag", "vhelio", "vrelerr"):
        a[col] = pd.to_numeric(a[col], errors="coerce")
    a = a.dropna(subset=["jd", "vhelio"])
    if set(a.apogee_id) != {APID} or not a.visit_id.is_unique:
        raise ValueError("Unexpected APOGEE visits")
    a = a.query("snr>0 and vrelerr>0 and starflag==0").sort_values("jd")
    if len(a) != 16:
        raise ValueError("Expected 16 unflagged APOGEE visits")
    iers.conf.auto_download = False
    loc = EarthLocation.from_geodetic(-105.8204, 32.7804, 2788)
    t = Time(a.jd.to_numpy(), format="jd", scale="utc", location=loc)
    source = SkyCoord(295.17538, 45.930908, unit="deg")
    dates = (t.tdb + t.light_travel_time(source)).jd
    return dates, np.ones((len(a), 1)), a.vhelio.to_numpy(), a.vrelerr.to_numpy()


def residual_operator(x, y, err):
    """Project out nuisance terms. Never reduce errors below quoted values."""
    z = x / err[:, None]
    q = np.linalg.qr(z, mode="reduced")[0]
    op = (np.eye(len(x)) - q @ q.T) / err
    scale = max(1., np.linalg.norm(op @ y) / np.sqrt(len(y) - x.shape[1]))
    print("Observations, uncertainty multiplier", len(y), scale)
    return op / scale


def penalty(op, y, model):
    # Difference after subtracting each fixed orbit and refitting the baseline.
    residual = op @ y
    signal = model @ op.T
    return np.sum(signal**2, axis=1) - 2*signal @ residual


def ellipse(mean, e):
    """In-plane position and velocity divided by a and a times mean motion."""
    if e == 0:
        return np.cos(mean), np.sin(mean), -np.sin(mean), np.cos(mean)
    mean = (mean + np.pi) % (2*np.pi) - np.pi
    u = mean + .85*e*np.sign(np.sin(mean))
    for _ in range(8):
        u -= (u - e*np.sin(u) - mean) / (1 - e*np.cos(u))
    if np.max(abs(u - e*np.sin(u) - mean)) > 1e-10:
        raise ArithmeticError("Kepler equation did not converge")
    c, s = np.cos(u), np.sin(u)
    k = np.sqrt(1 - e**2)
    return c - e, k*s, -s/(1 - e*c), k*c/(1 - e*c)


def grid(astro, rv, count=4096, seed=1618, eccentricity=0.):
    t, x, y, err = astro
    v, z, speed, sigma = rv
    sky = residual_operator(x, y, err)
    doppler = residual_operator(z, speed, sigma)
    rng = np.random.default_rng(seed)
    node, phase = rng.uniform(0, 2*np.pi, (2, count, 1))
    cosi = rng.uniform(-1, 1, (count, 1))
    sini = np.sqrt(1 - cosi**2)
    east, north = x[:, :2].T
    along = east*np.cos(node) + north*np.sin(node)
    across = (north*np.cos(node) - east*np.sin(node))*cosi
    peri = rng.uniform(0, 2*np.pi, (count, 1)) if eccentricity else 0.
    cp, sp = np.cos(peri), np.sin(peri)
    rows = []
    for ratio in (.25, .5, .7, .9, 1.):
        mass_fraction = ratio / (1 + ratio)
        # Illustrative main-sequence light ratio, not a measured flux.
        photo = mass_fraction - ratio**4 / (1 + ratio**4)
        for axis in (1, 3, 5, 10, 15, 20, 30, 60):
            years = np.sqrt(axis**3 / (MASS * (1 + ratio)))
            omega = 2*np.pi / (years * 365.25)
            theta = (t - J2010)*omega + phase
            a, b, _, _ = ellipse(theta, eccentricity)
            motion = axis*photo*PARALLAX*(along*(cp*a - sp*b) + across*(sp*a + cp*b))
            sky_cost = penalty(sky, y, motion)
            # Two limiting assumptions about which spectral lines are tracked.
            _, _, da, db = ellipse((v - J2010)*omega + phase, eccentricity)
            orbital = axis*omega*149597870.7/86400*sini*(sp*da + cp*db)
            primary = penalty(doppler, speed, orbital*mass_fraction)
            blended = penalty(doppler, speed, orbital*photo)
            hits = [np.mean(cost > 25) for cost in (sky_cost, sky_cost+primary, sky_cost+blended)]
            rows.append((ratio, axis, years, *hits))
    return pd.DataFrame(rows, columns=["q", "au", "years", "sky", "primary_rv", "blended_rv"])


def eclipses(rv, fits, secondary=.08):
    """Test both velocity signs at the observed conjunction, including 2P aliases."""
    t, x, y, err = rv
    op = residual_operator(x, y, err)
    omega = np.deg2rad(np.arange(360))[:, None]
    true = np.pi/2 - omega
    co, si = np.cos(omega), np.sin(omega)
    rows = []
    for r in fits.query("rs == 1.65 and key != 'known'").itertuples():
        for mult in (1, 2):
            period = mult*r.p
            scale = (2*np.pi*GM_sun.value/(period*86400))**(1/3)
            scale *= secondary / (MASS + secondary)**(2/3) / 1000
            phase = 2*np.pi*(t - 2454833 - r.epoch)/period
            for e in np.arange(91)/100:
                # True anomaly at conjunction converted to mean anomaly.
                u = np.arctan2(np.sqrt(1 - e**2)*np.sin(true), e + np.cos(true))
                _, _, da, db = ellipse(phase + u - e*np.sin(u), e)
                velocity = scale*(da*si + db*co)
                # The better of the two signs gives Δχ² = A*f² - 2*B*f
                # where f rescales the projected velocity for a different mass.
                projected = velocity @ op.T
                a = np.sum(projected**2, axis=1)
                b = abs(projected @ (op @ y))
                best = a - 2*b
                max_scale = np.max((b + np.sqrt(b*b + 25*a)) / a)
                target = max_scale * secondary / (MASS + secondary)**(2/3)
                mass = brentq(lambda m: m / (MASS + m)**(2/3) - target, 0, 10)
                rows.append((r.key, mult, e, best.min(), np.sum(best <= 25),
                             mass * GM_sun.value / GM_jup.value))
    return pd.DataFrame(rows, columns=["signal", "factor", "ecc", "min_delta",
                                       "surviving", "max_jupiter"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    root = Path("data/k4/9412623")
    parser.add_argument("--gaia", type=Path, default=root/"astrometry.parquet")
    parser.add_argument("--apogee", type=Path, default=root/"visits.tsv")
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    if args.fetch:
        for path, download in [(args.gaia, fetch_gaia), (args.apogee, fetch_rv)]:
            if not path.exists():
                path.parent.mkdir(parents=True, exist_ok=True)
                download(path)
    sky, rv = astrometry(args.gaia), velocities(args.apogee)
    for e in (0., .6):
        print("Eccentricity", e)
        print(grid(sky, rv, eccentricity=e).round(4).to_string(index=False))
    fits = pd.read_csv("results/k5/9412623/fits.csv")
    eb = eclipses(rv, fits)
    for limit in (0., .6, .8, .9):
        print("Eccentricity up to", limit)
        print(eb[eb.ecc <= limit].groupby(["signal", "factor"]).agg(
            minimum=("min_delta", "min"), surviving=("surviving", "sum"),
            max_jupiter=("max_jupiter", "max")))
