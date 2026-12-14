"""Fixed-phase tests of secondary eclipses and the light available to a deep blend."""

from functools import lru_cache

import numpy as np
import pandas as pd
from density_likelihood import axis
from legacy_survey import BASE
from scipy.sparse import csr_matrix
from toi707_events import combine, mask, measure, windows
from toi707_inputs import CLOCK, LEVEL, load

# End of each basis function is zero outside the modeled half-window.
GRID = np.arange(0.0, 241.0, 1.0)
MASS, RADIUS = 0.99, 0.978


def linear(x):
    u = np.minimum(np.abs(x) * 60, len(GRID) - 1)
    i = np.minimum(np.floor(u).astype(int), len(GRID) - 2)
    r = np.arange(len(i))
    return csr_matrix(
        (np.r_[1 - u + i, u - i], (np.r_[r, r], np.r_[i, i + 1])),
        shape=(len(i), len(GRID)),
    )


def cases(data, body, field, degree):
    h = CLOCK[body][2]
    a = []
    for row, index, x, z in windows(data, body):
        if not row["accept"]:
            continue
        y = data[field + "_FLUX"].to_numpy()[index]
        s = data[field + "_FLUX_ERR"].to_numpy()[index]
        obs, _ = measure(x, y, s, z, h, LEVEL[body], degree)
        level = np.median(y[z == 0])
        loss = (1 - y / level) * 1e6
        sd = s / level * 1e6 * obs["error"] / obs["formal"]
        trend = np.column_stack([x**j for j in range(degree + 1)])
        q = np.linalg.qr(trend / sd[:, None])[0]
        H = linear(x).multiply(1 / sd[:, None]).tocsr()
        u = H.T @ q
        v = loss / sd
        G = (H.T @ H).toarray() - u @ u.T
        g = H.T @ v - u @ (q.T @ v)
        # A full time-domain fit must agree with the projected quadratic form.
        t = np.clip((h / 2 - GRID / 60) / (0.16 * h), 0, 1)
        depth = t @ g / (t @ G @ t)
        # Compare the identical interpolated prediction to a direct fit.
        full = np.column_stack([trend, linear(x) @ t])
        check = np.linalg.lstsq(full / sd[:, None], loss / sd, rcond=None)[0][-1]
        np.testing.assert_allclose(depth, check, rtol=1e-8, atol=1e-6)
        assert abs(depth - obs["depth"]) < 0.02 * obs["error"]
        a.append((G, g))
    return np.stack([r[0] for r in a]), np.stack([r[1] for r in a])


@lru_cache(None)
def disk(k, limb):
    # Integrate the covered angle on each ring of the source disk.
    # Full inner rings have a polynomial primitive. On the partial rings
    # use a sine substitution to regularize both contact singularities.
    u1, u2 = limb

    def primitive(r):
        return (
            (1 - u1 - u2) * r**2 / 2
            + (u1 + 2 * u2) * (1 - (1 - r * r) ** 1.5) / 3
            - u2 * (r**2 / 2 - r**4 / 4)
        )

    norm = primitive(1.0)
    z = np.linspace(max(0.0, k - 1), k + 1, 4097)
    full = np.clip(k - z, 0, 1)
    y = primitive(full)
    low = np.abs(z - k)
    high = np.minimum(z + k, 1.0)
    half = (high - low) / 2
    use = (half > 0) & (z > 1e-12)
    nodes, w = np.polynomial.legendre.leggauss(40)
    angle = nodes * np.pi / 2
    jac = w * np.cos(angle) * np.pi / 2
    r = low[use, None] + half[use, None] * (1 + np.sin(angle))
    mu = np.sqrt(np.maximum(0, 1 - r * r))
    intensity = 1 - u1 * (1 - mu) - u2 * (1 - mu) ** 2
    d = z[use, None]
    theta = np.arccos(np.clip((d * d + r * r - k * k) / (2 * d * r), -1, 1))
    y[use] += half[use] * ((theta * intensity * r) @ jac) / np.pi
    y[-1] = 0.0  # tangency, exact at z == 1+k
    return z, np.clip(y / norm, 0, 1)


def profile(p, k, b, a, limb):
    time = GRID[:, None] + np.arange(-0.8, 1, 0.4)
    z = np.sqrt(b * b + (a * a - b * b) * np.sin(2 * np.pi * time / (1440 * p)) ** 2)
    return np.interp(z, *disk(k, limb)).mean(axis=1)


def planet_bank(body):
    p, _, h = CLOCK[body]
    a = axis(p) * MASS ** (1 / 3) / RADIUS
    signatures = []
    for k in np.arange(0.006, 0.0501, 0.0005):
        for b in np.arange(0, 1 + k, 0.005):
            H = (
                24
                * p
                / np.pi
                * np.arcsin(np.sqrt(((1 + k) ** 2 - b * b) / (a * a - b * b)))
            )
            if abs(H / h - 1) > 0.45 or H > 7.9:
                continue
            signatures.append((k, b, a, H, 1e6))
    return bank(p, signatures, (0.4, 0.2))


def binary_bank(body):
    # Parameterize constant angular speed by the circular a/R that would
    # give each trial duration. It need not be the catalog host density.
    p, _, h = CLOCK[body]
    signatures = []
    for k in [
        0.1,
        0.2,
        0.3,
        0.5,
        0.65,
        0.75,
        0.85,
        0.95,
        1.0,
        1.2,
        1.5,
        2.0,
        3.0,
        5.0,
        8.0,
    ]:
        for b in np.linspace(0, 1 + k, 33)[:-1]:
            for H in h * np.arange(0.50, 2.81, 0.05):
                a = np.sqrt(
                    b * b + ((1 + k) ** 2 - b * b) / np.sin(np.pi * H / (24 * p)) ** 2
                )
                signatures.append((k, b, a, H, np.nan))
    return bank(p, signatures, (0.4, 0.2))


def bank(p, pars, limb):
    mat = np.stack([profile(p, k, b, a, limb) for k, b, a, H, _ in pars])
    assert np.isfinite(mat).all() and np.max(mat[:, -1]) == 0
    return np.array(pars), mat


def compare(body, label, mats, vecs, small, deep, limits):
    G, g = mats.sum(axis=0), vecs.sum(axis=0)
    results = []

    def fit(name, templates, which, limit, cap):
        params, U = templates
        u = U[which]
        num = u @ g
        den = np.einsum("ij,ij->i", u @ G, u)
        if cap:
            weights = np.clip(num / np.maximum(den, 1e-16), 0, limit)
        else:
            weights = np.full_like(num, limit)
        gain = 2 * weights * num - weights**2 * den
        j = np.argmax(gain)
        k, b, a, H, _ = params[which][j]
        m = u[j] * weights[j]
        by_event = 2 * vecs @ m - np.einsum("ijk,j,k->i", mats, m, m, optimize=True)
        return (
            {
                "model": name,
                "radius_ratio": k,
                "impact": b,
                "a_R": a,
                "duration_h": H,
                "source_flux_ppm": weights[j],
                "peak_ppm": max(m),
                "gain": gain[j],
            },
            m,
            by_event,
        )

    ref, m0, e0 = fit("host", small, slice(None), 1e6, False)
    others = [(ref, m0, e0)]
    ks = deep[0][:, 0]
    others.append(fit("free_dilution", deep, slice(None), 30000, True))
    for tic, amount in limits.items():
        others.append(fit(f"{tic}_equal", deep, ks == 1, amount / 2, False))
        others.append(fit(f"{tic}_dark", deep, ks <= 1, amount, False))
        others.append(fit(f"{tic}_larger", deep, ks > 1, amount, True))
        others.append(fit(f"{tic}_bright", deep, ks <= 1, amount * 10**0.12, True))
    for row, m, ev in others:
        delta = e0 - ev
        v = m0 - m
        D = v @ G @ v
        # Cross-check the signed discrimination on the two noiseless injections.
        inv0 = m0 @ G @ m0 - 2 * m @ G @ m0 + m @ G @ m
        inv1 = m @ G @ m - 2 * m0 @ G @ m + m0 @ G @ m0
        np.testing.assert_allclose([inv0, inv1], [D, D], atol=1e-6)
        results.append(
            dict(
                body=body,
                baseline=label,
                events=len(vecs),
                **row,
                host_gain=delta.sum(),
                leave_min=delta.sum() - delta.max(),
                leave_max=delta.sum() - delta.min(),
                separation_sigma=np.sqrt(max(D, 0)),
            )
        )
    return results


def parity(data):
    a = pd.read_csv(BASE / "toi707_events.csv")
    d = a.query("body=='candidate' and degree==1")
    data["blank"] = data.good & mask(data.TIME, "candidate", True)
    output = []
    for field in ["PDCSAP", "SAP"]:
        t = d[d.flux == field]
        secondary = []
        for row, index, x, z in windows(data, "candidate", CLOCK["candidate"][0] / 2):
            vals = data[field + "_FLUX"].to_numpy()[index]
            errors = data[field + "_FLUX_ERR"].to_numpy()[index]
            secondary.append(measure(x, vals, errors, z, CLOCK["candidate"][2], 185)[0])
        for key, value in [
            ("even", t[t.k % 2 == 0]),
            ("odd", t[t.k % 2 == 1]),
            ("secondary", pd.DataFrame(secondary)),
        ]:
            output.append(dict(flux=field, test=key, **combine(value)))
    return pd.DataFrame(output)


def run():
    data = load()
    e = parity(data)
    e.to_csv("toi707_parity.csv", index=False, float_format="%.12g")
    print(e.iloc[:, :6].round(2).to_string(index=False), flush=True)
    limits = (
        pd.read_csv(BASE / "toi707_blends.csv")
        .iloc[1:3]
        .set_index("tic")
        .fraction_ppm.to_dict()
    )
    assert set(limits) == {736234566, 736234567}
    rows = []
    for body in ["candidate", "b"]:
        small = planet_bank(body)
        if body == "candidate":
            deep = binary_bank(body)
        settings = (
            [("PDCSAP", 1), ("SAP", 1), ("PDCSAP", 2)]
            if body == "candidate"
            else [("PDCSAP", 1)]
        )
        for field, degree in settings:
            mats, vecs = cases(data, body, field, degree)
            if body == "b":
                # b is a positive control on host geometry only.
                pars, u = small
                j = np.argmax(
                    2e6 * (u @ vecs.sum(axis=0))
                    - 1e12 * np.einsum("ij,ij->i", u @ mats.sum(axis=0), u)
                )
                k, b, a, H, _ = pars[j]
                rows.append(
                    {
                        "body": "b",
                        "baseline": "PDCSAP1",
                        "events": len(mats),
                        "model": "host",
                        "radius_ratio": k,
                        "impact": b,
                        "a_R": a,
                        "duration_h": H,
                        "source_flux_ppm": 1e6,
                        "peak_ppm": 1e6 * max(u[j]),
                    }
                )
            else:
                rows.extend(
                    compare(body, field + str(degree), mats, vecs, small, deep, limits)
                )
    table = pd.DataFrame(rows)
    table.to_csv("toi707_eclipse.csv", index=False, float_format="%.12g")
    print(table[table.baseline == "PDCSAP1"].round(2).to_string(index=False))


if __name__ == "__main__":
    run()
