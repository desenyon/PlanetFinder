from phot import *
from scipy.optimize import least_squares


def trap(x, h=2.726):
    return np.clip((h / 2 - abs(x)) / (0.16 * h) + 0.5, 0, 1)


def listed():
    p, e, h = a.pl_orbper, a.pl_tranmid - 2457000, a.pl_trandurh
    ts = []
    ys = []
    ns = []
    sg = []
    ids = []
    for s, t, y in data("5034", True):
        ok = (abs(phase(t, *targets["outer"][:2])) > 3.5) & (
            abs(phase(t, *targets["inner"][:2])) > 2.4
        )
        x = phase(t, p, e)
        cyc = np.rint((t - e) / p)
        for k in np.unique(cyc):
            m = (cyc == k) & (abs(x) < 10) & ok
            xx = x[m]
            z = y[m]
            if min(sum(xx < -5), sum(xx > 5)) < 4 or sum(abs(xx) < 3) < 5:
                continue
            out = abs(xx) > 4.8
            r = z / np.polyval(np.polyfit(xx[out], z[out], 1), xx) - 1
            ts.extend(xx)
            ys.extend(r)
            ns.extend(cyc[m])
            sg.extend([mad(r[out])] * len(r))
            ids.extend([s] * len(r))
    x, y, n, sig, ids = map(np.array, [ts, ys, ns, sg, ids])

    def residual(v):
        mid = v[0] + v[1] * n
        return (y + v[2] * trap(x - mid, v[3])) / sig

    r = least_squares(residual, [0, -0.01, 0.002, 2.7], loss="soft_l1")
    print(r.x)
    print(p + r.x[1] / 24, e + r.x[0] / 24)
    for s in np.unique(ids):
        m = ids == s
        offsets = np.arange(-4, 4, 0.025)
        scores = [np.sum((y[m] + 0.002 * trap(x[m] - o)) ** 2) for o in offsets]
        print(s, np.median(n[m]), offsets[np.argmin(scores)])
    return p + r.x[1] / 24, e + r.x[0] / 24, r.x[-1]


if __name__ == "__main__":
    targets["listed"] = listed()
    for name in targets:
        folded("5034", name)
