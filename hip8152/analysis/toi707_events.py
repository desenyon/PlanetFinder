"""A fixed phase test of every eligible TOI-707 event including empty predictions."""

import numpy as np
import pandas as pd
from toi669_inputs import shape
from toi707_inputs import CLOCK, LEVEL, load


def dt(t, clock):
    p, e, _h = clock
    return 24 * ((t - e + p / 2) % p - p / 2)


def mask(t, body, displaced=False):
    keep = np.ones(len(t), bool)
    for other, clock in CLOCK.items():
        if body != other or displaced:
            keep &= abs(dt(t, clock)) > clock[2] / 2 + 0.4
    return keep


def measure(x, y, sigma, z, h, level, degree=1):
    """Time in hours. The operator is also used on individual pixels."""
    scale = np.median(y[z == 0])
    flux = (y / scale - 1) * 1e6
    err = sigma / scale * 1e6
    mat = np.column_stack([*[x**i for i in range(degree + 1)], -z])
    op = np.linalg.pinv(mat / err[:, None]) / err
    coeff = op @ flux
    res = flux - mat @ coeff
    formal = np.linalg.norm(op[-1] * err) * max(1, np.std(res / err, ddof=mat.shape[1]))
    noise = []
    for off in (0, 0.5):
        step = np.floor(2 * x + off).astype(int)
        n = len(np.unique(step))
        part = np.bincount(step - step.min(), weights=res * op[-1])
        noise.append(np.linalg.norm(part) * np.sqrt(n / (n - 1)))
    injected = (y * (1 - z * level / 1e6) / scale - 1) * 1e6
    gain = (op[-1] @ injected - coeff[-1]) / level
    return {
        "depth": coeff[-1],
        "formal": formal,
        "block": max(noise),
        "error": max(formal, *noise),
        "gain": gain,
    }, op[-1]


def windows(data, body, offset=0):
    p, e, h = CLOCK[body]
    e += offset
    t = data.TIME.to_numpy()
    lo = int(np.ceil((t.min() - e - h / 48) / p))
    hi = int(np.floor((t.max() - e + h / 48) / p))
    good = data.good.to_numpy()
    keep = good & mask(t, body, bool(offset)) if not offset else data.blank.to_numpy()
    for k in range(lo, hi + 1):
        mid = e + p * k
        i, j = np.searchsorted(t, [mid - 8 / 24, mid + 8 / 24])
        use = np.flatnonzero(keep[i:j]) + i
        x = (t[use] - mid) * 24
        z = shape(t[use], (p, mid, h))
        inside = z > 0
        before = sum(x < -h / 2)
        after = sum(x > h / 2)
        total = np.sum(abs(t[i:j] - mid) < h / 48)
        ok = sum(inside) >= 15 * h and min(before, after) >= 30
        if offset and not ok:
            continue
        row = {
            "body": body,
            "k": k,
            "mid": mid,
            "sector": int(data.sector.iat[i]) if i < j else -1,
            "inside": total,
            "valid": int(np.sum((abs(t[i:j] - mid) < h / 48) & good[i:j])),
            "retained": sum(inside),
            "before": before,
            "after": after,
            "accept": bool(ok),
        }
        yield row, use, x, z


def estimates(data, body, offset=0):
    rows = []
    h = CLOCK[body][2]
    fields = ["PDCSAP"] if offset else ["PDCSAP", "SAP"]
    inputs = {
        tag: (data[tag + "_FLUX"].to_numpy(), data[tag + "_FLUX_ERR"].to_numpy())
        for tag in fields
    }
    for row, use, x, z in windows(data, body, offset):
        if not row["accept"]:
            yield row, []
            continue
        rows = []
        for tag, (f, err) in inputs.items():
            for degree in [1] if offset else [1, 2]:
                res, _ = measure(x, f[use], err[use], z, h, LEVEL[body], degree)
                rows.append(
                    dict(
                        body=body,
                        k=row["k"],
                        sector=row["sector"],
                        mid=row["mid"],
                        flux=tag,
                        degree=degree,
                        **res,
                    )
                )
        yield row, rows


def combine(table):
    y = table.depth.to_numpy()
    err = table.error.to_numpy()
    w = err**-2
    noise = sum(w) ** -0.5
    w /= w.sum()
    depth = w @ y
    scatter = np.std(y, ddof=1) / np.sqrt(len(y))
    se = max(noise, scatter)
    leave = (depth - w * y) / (1 - w)
    return {
        "n": len(y),
        "positive": sum(y > 0),
        "depth": depth,
        "uncertainty": se,
        "snr": depth / se,
        "propagated": noise,
        "scatter": scatter,
        "median": np.median(y),
        "leave_min": leave.min(),
        "leave_max": leave.max(),
        "max_weight": w.max(),
        "red_chi2": np.sum(((y - depth) / err) ** 2) / (len(y) - 1),
        "gain": w @ table.gain.to_numpy(),
    }


def run():
    data = load()
    data["blank"] = data.good.to_numpy() & mask(data.TIME.to_numpy(), "all")
    rows = []
    checks = []
    for body in CLOCK:
        for row, values in estimates(data, body):
            checks.append(row)
            rows.extend(values)
    coverage = pd.DataFrame(checks)
    fits = pd.DataFrame(rows)
    groups = []
    for (body, flux, degree), tab in fits.groupby(["body", "flux", "degree"]):
        for label, g in [
            ("full", tab),
            ("early", tab[tab.mid <= (data.TIME.min() + data.TIME.max()) / 2]),
            ("late", tab[tab.mid > (data.TIME.min() + data.TIME.max()) / 2]),
        ]:
            if len(g) >= 2:
                groups.append(
                    dict(
                        body=body, flux=flux, degree=degree, sample=label, **combine(g)
                    )
                )
    joint = pd.DataFrame(groups)
    print(
        coverage.groupby("body").agg(
            {"inside": "sum", "valid": "sum", "retained": "sum", "accept": "sum"}
        )
    )
    print(
        joint.query("sample=='full' or (body=='candidate' and degree==1)")
        .round(2)
        .to_string(index=False)
    )
    for key, table in [("coverage", coverage), ("events", fits), ("joint", joint)]:
        table.to_csv("toi707_" + key + ".csv", index=False, float_format="%.12g")
    controls = []
    for offset in (
        np.r_[-np.arange(1, 257), np.arange(1, 257)] * CLOCK["candidate"][0] / 514
    ):
        if abs(offset) < 0.5:
            continue
        alt = pd.DataFrame(
            [row for _, rows in estimates(data, "candidate", offset) for row in rows]
        )
        if len(alt) >= 3:
            controls.append(dict(offset=offset, **combine(alt)))
    ctrl = pd.DataFrame(controls)
    main = joint.query(
        "body=='candidate' and sample=='full' and degree==1 and flux=='PDCSAP'"
    ).iloc[0]
    matched = ctrl[abs(ctrl.n - main.n) <= 2]
    injected = (matched.depth + LEVEL["candidate"] * matched.gain) / matched.uncertainty
    summary = {
        "above_five": int(sum(injected >= 5)),
        "above_three": int(sum(injected >= 3)),
        "offsets": len(ctrl),
        "matched": len(matched),
        "higher": sum(matched.snr >= main.snr),
        "std": matched.depth.std(),
        "snr95": matched.snr.quantile(0.95),
        "snr99": matched.snr.quantile(0.99),
        "max_snr": matched.snr.max(),
    }
    print(summary)
    pd.DataFrame([summary]).to_csv("toi707_null.csv", index=False, float_format="%.12g")


if __name__ == "__main__":
    run()
