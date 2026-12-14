from phot import *


def measure(group, phases, name, offset=0):
    p, e, h = phases[name]
    ep = e + offset / 24
    results = []
    for s, t, y in group:
        n0 = int(np.ceil((t[0] - ep) / p))
        n1 = int(np.floor((t[-1] - ep) / p))
        cad = np.median(np.diff(t)) * 24
        width = max(5, 2 * h)
        for n in range(n0, n1 + 1):
            mid = ep + n * p
            i, j = np.searchsorted(t, mid + np.array([-width, width]) / 24)
            tx = t[i:j]
            ok = np.ones(len(tx), bool)
            for other, (p1, e1, h1) in phases.items():
                if name != other or offset:
                    ok &= abs(phase(tx, p1, e1)) > 0.7 * h1 + 0.55
            x = 24 * (tx[ok] - mid)
            z = y[i:j][ok]
            if (
                min(sum(x < -(0.65 * h + 0.15)), sum(x > 0.65 * h + 0.15)) * cad < 1
                or sum(abs(x) < h / 2) * cad < 0.55 * h
            ):
                continue
            out = abs(x) > 0.65 * h + 0.15
            r = z / np.polyval(np.polyfit(x[out], z[out], 1), x) - 1
            sig = mad(r[out])
            ok = abs(r) < 7 * sig + 0.003
            x = x[ok]
            r = r[ok]
            shape = np.clip(0.5 + (0.5 * h - abs(x)) / (0.16 * h), 0, 1)
            X = np.column_stack([np.ones(len(x)), x])
            v = shape - X @ np.linalg.lstsq(X, shape, rcond=None)[0]
            w = v @ v / (sig * 1e6) ** 2
            if w > 0:
                results.append((s, n, -v @ r / (v @ v) * 1e6, w))
    return np.array(results).reshape(-1, 4)


def stats(a):
    if len(a) < 2:
        return np.nan, np.nan, np.nan
    s, n, y, w = a.T
    dep = w @ y / w.sum()
    sig = w.sum() ** -0.5
    err = np.linalg.norm(w * (y - dep) / np.sqrt(1 - w / w.sum())) / w.sum()
    return dep, sig, err


def checks(star, name):
    blocks = list(data(star))
    phases = hip if star == "hip" else targets
    p, e, h = phases[name]
    obs = measure(blocks, phases, name)
    s, n, y, w = obs.T
    shifts = np.linspace(1.5 * h, 24 * p - 1.5 * h, 501)
    samples = [measure(blocks, phases, name, off) for off in shifts]
    ctrl = np.array([stats(a) for a in samples])
    z = ctrl[:, 0] / ctrl[:, 1]
    scale = max(1, np.nanstd(z, ddof=1))
    summary = []

    def show(label, a):
        d, se, ev = stats(a)
        err = max(se * scale, ev)
        summary.append((star, name, label, len(a), d, err, d / err))
        print(star, name, label, len(a), round(d, 1), round(err, 1), round(d / err, 2))

    show("all", obs)
    show("odd", obs[n % 2 == 1])
    show("even", obs[n % 2 == 0])
    show("secondary", measure(blocks, phases, name, 12 * p))
    show("early", obs[s <= (97 if star == "hip" else 93)])
    show("late", obs[s > (97 if star == "hip" else 93)])
    show("sap", measure(list(data(star, raw=True)), phases, name))
    if star == "5034":
        show(
            "earlyQLP",
            measure([b for b in data(star, True) if b[0] < 50], phases, name),
        )
    for k in np.unique(s):
        show("S" + str(int(k)), obs[s == k])
    rng = np.random.default_rng(4202)
    draws = np.zeros((50000, 2))
    for k in np.unique(s):
        B = []
        for a in samples:
            v = a[a[:, 0] == k]
            if len(v):
                B.append([v[:, 2] @ v[:, 3], v[:, 3].sum()])
        draws += np.array(B)[rng.integers(len(B), size=len(draws))]
    zobs = stats(obs)[0] / stats(obs)[1]
    print(
        "scatter",
        scale,
        "trial exceedances",
        sum(z >= zobs),
        "sector shifts",
        sum(draws[:, 0] / np.sqrt(draws[:, 1]) >= zobs),
        flush=True,
    )
    pd.DataFrame(obs, columns=["sector", "cycle", "depth", "weight"]).to_csv(
        star + name + "_events.csv", index=False
    )
    return summary


if __name__ == "__main__":
    rows = []
    for key, name in [("hip", "short"), ("5034", "outer"), ("5034", "inner")]:
        rows += checks(key, name)
    pd.DataFrame(
        rows, columns=["key", "name", "test", "n", "depth", "error", "z"]
    ).to_csv("photometry.csv", index=False)
