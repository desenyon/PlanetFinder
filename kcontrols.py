"""Off-phase controls, parity and independent noise checks at the original frozen timings."""

from kvets import R, curves, events, np, pd, stack, stats


def check(k, tag, period=None):
    f = pd.read_csv(R / f"frozen/{tag}.csv").query("kic==@k")
    r = f.iloc[0] if period is None else f.loc[abs(f.p - period).idxmin()]
    if period is not None:
        assert abs(r.p - period) < 0.0001
    prefix = str(k) if period is None else f"{k}_{period:.5f}"
    p, e, h = r.p, r.e, r.h
    rows = []
    controls = []
    for col, scale, smooth in [
        ("PDCSAP_FLUX", 1, 26 if R.name == "k6" else 13),
        ("SAP_FLUX", 1, 26 if R.name == "k6" else 13),
        ("SAP_FLUX", 1.5, 52 if R.name == "k6" else 28),
        ("PDCSAP_FLUX", 0.85, 22),
    ]:
        z = stack(
            curves(k, col=col, scale=scale, smooth=smooth)
            + curves(k, True, col=col, scale=scale, smooth=smooth)
        )
        a = events(z, p, e, h)
        n, d, w, q = a
        for key, b in [
            ("all", a),
            ("even", a[:, n % 2 == 0]),
            ("odd", a[:, n % 2 == 1]),
            ("test", a[:, q >= 14]),
            ("first", a[:, q < 14]),
            ("opposite", events(z, p, e + p / 2, h)),
        ]:
            rows.append([col, scale, smooth, key, len(b[0]), *stats(b)])
        if col == "SAP_FLUX" and scale == 1:
            for frac in np.linspace(0, 1, 721)[:-1]:
                if min(frac, 1 - frac) * p * 24 < max(3, 2 * h):
                    continue
                controls.append([frac, *stats(events(z, p, e + frac * p, h))])
            g = pd.DataFrame(controls, columns="frac dep err z".split())
            g.to_csv(R / f"{prefix}_controls.csv", index=False)
            print(
                k,
                "controls",
                len(g),
                g.dep.mean(),
                g.dep.std(),
                g.z.min(),
                g.z.max(),
                g.z.std(),
            )
    f = pd.DataFrame(rows, columns="col scale smooth group ne dep err z".split())
    print(
        f.query('group=="all" or (col=="SAP_FLUX" and scale==1)')
        .round(2)
        .to_string(index=False)
    )
    f.to_csv(R / f"{prefix}_depths.csv", index=False)


if __name__ == "__main__":
    check(10130039, "A")
    check(5289854, "G")
