"""Check duration, timing drift and depth stability of the short signal across quarters."""

from scipy.optimize import least_squares
from scipy.stats import chi2

from kfit import R, data, np, pd, profile


def main():
    m = pd.read_csv(R / "models.csv").query('sample=="mix"').iloc[0]
    d = data()
    u = d["mix"]
    u = u[abs(u.x) < 1.35]

    def estimate(group, free=False):
        x, n, y, w, s = group[["x", "n", "y", "width", "sig"]].to_numpy().T

        def template(shift):
            return profile([m.delta + shift, m.dr, m.k, m.b], x, n, w) / m.depth

        def error(v):
            return (y + v[0] * template(v[1])) / s

        if free:
            fit = least_squares(
                error, [m.depth, 0], bounds=([0, -0.24], [240, 0.24]), x_scale="jac"
            )
            dep, dt = fit.x
            cov = np.linalg.pinv(fit.jac.T @ fit.jac)
            terr = np.sqrt(cov[1, 1]) * 60
        else:
            v = template(0)
            dep = -np.sum(v * y / s**2) / np.sum((v / s) ** 2)
            dt = terr = 0
        # Event-clustered sandwich uncertainty assumes independence only between events.
        v = template(dt)
        scores = pd.Series(v * (y + dep * v) / s**2).groupby(n).sum()
        err = np.sqrt(np.sum(scores**2)) / np.sum((v / s) ** 2)
        return len(scores), dep, err, 60 * dt, terr

    out = []
    for name, sub in [
        ("all", u),
        ("odd", u[u.n % 2 == 1]),
        ("even", u[u.n % 2 == 0]),
        ("short", u[u.q >= 12]),
        ("long", u[u.q < 12]),
    ]:
        out.append([name, *estimate(sub)])
    long = d["long"]
    long = long[abs(long.x) < 1.35]
    for label, sub in [
        ("same exposure Q1–11", long[long.q < 12]),
        ("same exposure Q12–17", long[long.q >= 12]),
    ]:
        print(label, estimate(sub))
    for key, g in u.groupby("q"):
        out.append([f"Q{int(key)}", *estimate(g)])
    for lo, hi in [(1, 4), (5, 8), (9, 11), (12, 14), (15, 17)]:
        out.append([f"Q{lo}-{hi}", *estimate(u[u.q.between(lo, hi)], True)])
    f = pd.DataFrame(
        out,
        columns=["part", "n", "depth", "err", "offset_minutes", "formal_timing_err"],
    )
    f.to_csv(R / "stability.csv", index=False)
    v = f.iloc[5:22]
    mu = np.average(v.depth, weights=1 / v.err**2)
    chisq = np.sum(((v.depth - mu) / v.err) ** 2)
    print(f.iloc[[0, 1, 2, 3, 4, -5, -4, -3, -2, -1]].round(2).to_string(index=False))
    print("quarter chi2", chisq, len(v) - 1, chi2.sf(chisq, len(v) - 1))


if __name__ == "__main__":
    main()
