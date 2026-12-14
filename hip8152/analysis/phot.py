from ground import *
from astropy.io import fits


def data(star, include_qlp=False, raw=False):
    for path in sorted(Path("raw").glob(star + "_s*_*.fits")):
        qlp = path.name.endswith("qlp.fits")
        if not (path.name.endswith("lc.fits") and not qlp or (include_qlp and qlp)):
            continue
        with fits.open(path) as f:
            a = f[1].data
            t = a["TIME"].astype(float)
            y = a[
                "SAP_FLUX" if raw else "KSPSAP_FLUX" if qlp else "PDCSAP_FLUX"
            ].astype(float)
            use = np.isfinite(t + y) & (y > 0) & (a["QUALITY"] == 0)
            t, y = t[use], y[use]
            yield f[0].header["SECTOR"], t, y / np.median(y)


def mad(z):
    return 1.4826 * np.median(abs(z - np.median(z)))


def events(star, name, inc=False, raw=False, slope=1, offset=0.0, exclude=()):
    phases = hip if star == "hip" else targets
    p, e, h = phases[name]
    rows = []
    for s, t, y in data(star, inc, raw):
        if s in exclude:
            continue
        cad = np.median(np.diff(t)) * 24
        ok = np.ones(len(t), bool)
        for other, (p1, e1, h1) in phases.items():
            if name != other or offset:
                ok &= abs(phase(t, p1, e1)) > 0.7 * h1 + 0.55
        ep = e + offset / 24
        n = np.rint((t - ep) / p).astype(int)
        x = phase(t, p, ep)
        m = np.flatnonzero(ok & (abs(x) < max(5, 2 * h)))
        if not len(m):
            continue
        for ij in np.split(m, np.flatnonzero(np.diff(n[m])) + 1):
            xx = x[ij]
            z = y[ij]
            out = abs(xx) > 0.65 * h + 0.15
            if (
                min(sum(xx < -(0.65 * h + 0.15)), sum(xx > (0.65 * h + 0.15))) * cad < 1
                or sum(abs(xx) < h / 2) * cad < 0.55 * h
            ):
                continue
            for _ in range(2):
                y0 = np.polyval(np.polyfit(xx[out], z[out], slope), xx)
                r = z / y0 - 1
                sig = mad(r[out])
                out &= abs(r) < 5 * sig
            good = abs(r) < 7 * sig + 0.003
            rows.append(
                pd.DataFrame(
                    dict(s=s, n=n[ij[0]], x=xx[good], r=r[good], sig=sig, cad=cad)
                )
            )
    return pd.concat(rows, ignore_index=True)


def profile(d, binwidth=1 / 6, extent=4.5):
    d = d[abs(d.x) < extent].copy()
    d["bin"] = np.floor(d.x / binwidth).astype(int)
    d["w"] = 1 / d.sig**2
    d["y"] = d.w * d.r
    d["t"] = d.w * d.x
    g = d.groupby("bin")[["w", "y", "t"]].sum()
    return pd.DataFrame(dict(x=g.t / g.w, y=g.y / g.w, err=g.w**-0.5)).reset_index(
        drop=True
    )


def folded(star, name, **kw):
    d = events(star, name, **kw)
    h = (hip if star == "hip" else targets)[name][2]
    b = profile(d, extent=min(4.5, 1.9 * h))
    off = abs(b.x) > 0.65 * h
    noise = max(b.y[off].std(), np.median(b.err))
    depth = -b.y[abs(b.x) < h * 0.32].mean()
    print(
        star,
        name,
        kw,
        "events",
        d.n.nunique(),
        "noise",
        round(noise * 1e6),
        "white",
        round(np.median(b.err) * 1e6),
        "depth",
        round(depth * 1e6),
        flush=True,
    )
    return b, noise, depth


if __name__ == "__main__":
    for star, names in [("hip", hip), ("5034", targets)]:
        for name in names:
            b, *_ = folded(star, name)
            folded(star, name, raw=True)
            b.to_csv(star + name + ".csv", index=False)
