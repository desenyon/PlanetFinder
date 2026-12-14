from local import *


def stress():
    rng = np.random.default_rng(49)
    parts = []
    for data in frames("hip"):
        _, count, s, info, x, a, obs, null, prf = sector(data, "hip", "short")
        rows = list(score(data, "short", "hip"))
        w = np.stack([1 / r[3].ravel() ** 2 for r in rows])
        ctr = prf.shape[0] // 2
        sc = np.zeros(prf.shape[0])
        inf = sc.copy()
        injection = sc.copy()
        for r, wi in zip(rows, w):
            v = r[2].ravel()
            sc += prf @ (wi * (v - np.average(v, weights=wi)))
            inf += (prf**2) @ wi - (prf @ wi) ** 2 / wi.sum()
            injection += (
                count
                * 187.1e-6
                * (prf @ (wi * (prf[ctr] - np.average(prf[ctr], weights=wi))))
            )
        coef = rng.integers(len(null), size=(500, len(rows)))
        # Same noise normalization as in the nominal calculation per transit.
        t = null[coef] / a[None, :, None]
        b = t - (t * w[None, :, :]).sum(-1)[:, :, None] / w.sum(-1)[None, :, None]
        D = prf @ (np.sum(b * w, axis=1)).T
        parts.append([inf, D, injection, sc, s])
        loc = np.argmax((D + injection[:, None]) / np.sqrt(inf[:, None]), axis=0)
        print(
            s,
            "pixel offset distribution, arcsec",
            np.percentile(np.hypot(loc % 61 - 30, loc // 61 - 30) * 2, [50, 68, 95]),
        )
    I = sum(r[0] for r in parts)
    N = sum(r[1] for r in parts)
    D = sum(r[2] for r in parts)
    Y = sum(r[3] for r in parts)

    def offsets(x):
        return np.hypot(x % 61 - 30, x // 61 - 30) * 2

    obs = offsets(np.argmax(Y / np.sqrt(I)))
    sim = offsets(np.argmax((N + D[:, None]) / np.sqrt(I[:, None]), axis=0))
    print(
        "naive displacement",
        obs,
        "fraction as large",
        np.mean(sim >= obs),
        "simulated",
        np.percentile(sim, [50, 68, 95]),
    )
    np.savetxt(
        "injected_offsets.csv", sim, delimiter=",", header="radius_arcsec", comments=""
    )


if __name__ == "__main__":
    stress()
