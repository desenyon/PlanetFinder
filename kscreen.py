"""Evaluate folded variability and astronomical aliases for signals persisting in reserve."""

from concurrent.futures import ProcessPoolExecutor

from kvets import R, curves, events, np, pd, stack, stats


def check(group):
    k, df = group
    z = stack(curves(k) + curves(k, True))
    rows = []
    t, y, s, q = z
    for r in df.itertuples():
        p, e, h = r.p, r.e, r.h
        a = events(z, p, e, h)
        dep, err, snr = stats(a)
        opp = stats(events(z, p, e + p / 2, h))[2]
        fac = 24 * p / h
        phase = ((t - e) / p + 0.5) % 1 - 0.5
        ok = (abs(phase) * fac > 1.15) & (abs(y) < 5 * s)
        # Fit sinusoid tests at integer harmonics, outside the proposed transit.
        w = 1 / s[ok] ** 2
        y0 = (y[ok] - np.average(y[ok], weights=w)) * w
        u = np.exp(2j * np.pi * phase[ok])
        c = u.copy()
        zs = []
        for i in range(1, min(20, int(p / 0.041)) + 1):
            zs.append(abs(np.sum(y0 * c)) * np.sqrt(2 / w.sum()))
            c *= u
        seas = [stats(a[:, a[3] % 4 == j])[0] for j in range(4)]
        rows.append(
            dict(
                kic=k,
                p=p,
                e=e,
                h=h,
                prior=r.prior,
                hold=r.test_snr,
                snr=snr,
                dep=dep,
                err=err,
                opposite=opp,
                harmonic=1 + np.argmax(zs),
                zmax=max(zs),
                season_min=min(seas),
                season_max=max(seas),
            )
        )
    return rows


if __name__ == "__main__":
    a = pd.concat(pd.read_csv(p) for p in R.glob("hold-*.csv")).sort_values(
        "test_snr", ascending=False
    )
    with ProcessPoolExecutor(4) as pool:
        f = pd.DataFrame(
            [
                row
                for group in pool.map(check, a.query("test_snr>2.6").groupby("kic"))
                for row in group
            ]
        ).sort_values("hold", ascending=False)
    f.to_csv(R / "screen.csv", index=False)
    print(
        f.query("zmax<5 and abs(opposite)<3")
        .drop_duplicates("kic")
        .round(3)
        .to_string(index=False)
    )
