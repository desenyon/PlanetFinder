from join import *
from scipy.stats import norm


def check(d):
    b, se, r, w = fit(d, output=False)
    t = d.BJD.values - 2457000
    y = d.RVel.values
    inst, ids = np.unique(d.Inst, return_inverse=True)
    ph = np.array([2 * np.pi * (t - e) / p for p, e in orbits])
    X = np.vstack([np.eye(len(inst))[ids].T, -np.sin(ph)]).T
    L = np.linalg.solve((X.T * w) @ X, X.T * w)
    residual = y - X @ b
    # Night-cluster sandwich and leave-one-night-out estimates.
    nights = np.unique(np.floor(t))
    groups = np.floor(t)[None, :] == nights[:, None]
    infl = groups @ (L[-1] * residual)
    cl = np.linalg.norm(infl) * np.sqrt(len(nights) / (len(nights) - 1))
    loo = []
    for g in groups:
        M = X[~g]
        wg = w[~g]
        yg = y[~g]
        loo.append(np.linalg.solve((M.T * wg) @ M, M.T @ (wg * yg))[-1])
    # Wild cluster resampling under the null, holding the fitted variance fixed.
    Z = X[:, :-1]
    r0 = y - Z @ np.linalg.solve((Z.T * w) @ Z, Z.T @ (w * y))
    scores = groups @ (L[-1] * r0)
    rng = np.random.default_rng(8152)
    sim = np.concatenate(
        [rng.choice([-1, 1], (5000, len(nights))) @ scores for _ in range(40)]
    )
    print(
        "instruments",
        inst,
        "nights",
        len(nights),
        "K",
        b[-1],
        "sig",
        se[-1],
        "cluster",
        cl,
        "loo",
        np.min(loo),
        np.max(loo),
        "p",
        np.mean(sim >= b[-1]),
        "boot sigma",
        np.std(sim),
    )
    return dict(
        n=len(t),
        nights=len(nights),
        K=b[-1],
        formal=se[-1],
        cluster=cl,
        leave_min=min(loo),
        leave_max=max(loo),
        tail=(1 + sum(sim >= b[-1])) / (1 + len(sim)),
    )


if __name__ == "__main__":
    esp = esps()
    hi = table()
    assert (esp.qc == 1).all() and esp["mask"].eq("G8").all()
    d = pd.concat([hi, esp], ignore_index=True)
    assert d.BJD.nunique() == len(d) == 120
    stats = [check(x) for x in [hi, esp, d]]
    pd.DataFrame(stats, index=["HIRES", "ESPRESSO", "combined"]).to_csv(
        "rv_summary.csv"
    )
    b, err, r, w = fit(d)
    p, e = orbits[-1]
    ph = ((d.BJD - 2457000 - e) / p + 0.5) % 1 - 0.5
    k = b[-1]
    pd.DataFrame(
        dict(
            phase=ph,
            instr=d.Inst,
            partial=r - k * np.sin(2 * np.pi * ph),
            noise=w**-0.5,
        )
    ).to_csv("rv_plot.csv", index=False)
    v = 203 * (0.838) ** (-2 / 3) * p ** (-1 / 3) / 317.83
    print(
        "m/s per earth mass",
        v,
        "M",
        k / v,
        err[-1] / v,
        "upper",
        (k + 1.65 * err[-1]) / v,
    )
    for subset in (esp, hi):
        fit(subset, 0, free=True)
    fit(d, 1)
    fit(d, 2)
    fit(d, free=True)
