"""RV-only search and stress tests of the photometry-based TOI-669 velocity prediction."""

import numpy as np
import pandas as pd
from scipy.linalg import solve_triangular
from scipy.optimize import minimize_scalar
from scipy.stats import chi2
from survey_inputs import read
from toi669_inputs import CLOCK, E, P


def data():
    rv = read()[1]
    d = rv[rv.TKS == "T000669"].sort_values("BJD").copy()
    assert len(d) == 62 and d.Inst.eq("HIRES").all()
    return d


def fit(x, y, noise):
    whiten = np.linalg.cholesky(noise)
    z = solve_triangular(whiten, x, lower=True)
    v = solve_triangular(whiten, y, lower=True)
    cov = np.linalg.inv(z.T @ z)
    beta = cov @ (z.T @ v)
    return beta, cov, np.sum((v - z @ beta) ** 2)


def curves(d):
    t = d.t.to_numpy()
    b = 2 * np.pi * (t - CLOCK["b"][1]) / CLOCK["b"][0]
    a = 2 * np.pi * (t - E) / P
    return (
        np.column_stack(
            [np.ones(len(t)), (t - t.mean()) / 365.25, -np.sin(b), np.cos(b)]
        ),
        -np.sin(a),
        np.cos(a),
    )


def models(d):
    t = d.t.to_numpy()
    base, z, cos = curves(d)
    y = d.RVel.to_numpy()
    shk = d.SHK.fillna(d.SHK.median()).to_numpy()
    shk = (shk - np.mean(shk)) / np.std(shk)
    harmonic = np.column_stack(
        [base, 2 * base[:, 2] * base[:, 3], 2 * base[:, 3] ** 2 - 1]
    )
    # Fixed 2 m/s white jitter and stress models with deliberately imposed
    # 2 m/s additional correlated noise. These are conditional errors.
    noise = np.diag(d.e_RVel.to_numpy() ** 2 + 2**2)

    def check(name, design, v):
        x = np.column_stack([design, z])
        b, c, loss = fit(x, y, v)
        f, g, _ = fit(np.column_stack([x, cos]), y, v)
        phase = np.arctan2(f[-1], f[-2])
        grad = np.array([-f[-1], f[-2]]) / np.sum(f[-2:] ** 2)
        dt = P / (2 * np.pi)
        return {
            "model": name,
            "K_ms": b[-1],
            "error_ms": np.sqrt(c[-1, -1]),
            "delta_chi2": fit(design, y, v)[2] - loss,
            "cosine_ms": f[-1],
            "shift_days": dt * phase,
            "shift_error": dt * np.sqrt(grad @ g[-2:, -2:] @ grad),
        }

    rows = [
        check("white", base, noise),
        check("b_harmonic", harmonic, noise),
        check("activity", np.column_stack([base, shk]), noise),
        check("both", np.column_stack([harmonic, shk]), noise),
    ]
    lag = t[:, None] - t
    for period in [3 * P, 32, 34, 4 * P, 45]:
        for life in [1.5, 4.0]:
            kern = 4 * np.exp(
                -0.5 * (lag / (period * life)) ** 2
                - 2 * np.sin(np.pi * lag / period) ** 2 / 0.5**2
            )
            rows.append(check(f"P{period:.4f}_life{life:g}", base, noise + kern))
    # Stress a coherent fourth harmonic near the candidate with a narrow-band process.
    for tau in [30, 100, 300]:
        kern = 4 * np.exp(-0.5 * (lag / tau) ** 2) * np.cos(2 * np.pi * lag / P)
        rows.append(check(f"coherent_{tau}d", base, noise + kern))
    return pd.DataFrame(rows)


def seasons(d):
    x, z, _ = curves(d)
    y = d.RVel.to_numpy()
    t = d.t.to_numpy()
    blocks = np.r_[0, np.cumsum(np.diff(t) > 50)]
    v = np.diag(d.e_RVel.to_numpy() ** 2 + 2**2)
    rows = []
    for block in np.unique(blocks):
        i = blocks == block
        sub = v[i][:, i]
        # Sparse seasons cannot constrain drift or a second quadrature well.
        # Fit only offset and two fixed-phase amplitudes within each season.
        b, c, _ = fit(np.column_stack([x[i, 0], x[i, 2], z[i]]), y[i], sub)
        scores = []
        for design in [x, np.column_stack([x, z])]:
            beta, cov, _ = fit(design[~i], y[~i], v[~i][:, ~i])
            r = y[i] - design[i] @ beta
            pred = sub + design[i] @ cov @ design[i].T
            scores.append(
                -0.5 * (np.linalg.slogdet(pred)[1] + r @ np.linalg.solve(pred, r))
            )
        rows.append(
            {
                "first": d.night.iloc[np.where(i)[0][0]],
                "last": d.night.iloc[np.where(i)[0][-1]],
                "n": sum(i),
                "K_ms": b[-1],
                "error_ms": np.sqrt(c[-1, -1]),
                "omitted_K_ms": beta[-1],
                "delta_predictive_loglike": scores[1] - scores[0],
            }
        )
    a = pd.DataFrame(rows)
    w = a.error_ms**-2
    scatter = np.sum(w * (a.K_ms - np.average(a.K_ms, weights=w)) ** 2)
    print("Season scatter", scatter, chi2.sf(scatter, len(a) - 1))
    return a


def blind(d):
    # Search after removing b, offset and drift, without a TESS period/phase prior.
    # Correct each sinusoid for the nuisance columns before ranking it.
    x, _, _ = curves(d)
    t = d.t.to_numpy()
    w = 1 / np.sqrt(d.e_RVel.to_numpy() ** 2 + 2**2)
    q = np.linalg.qr(x * w[:, None])[0]
    y = d.RVel.to_numpy() * w
    residual = y - q @ (q.T @ y)

    def basis(freq):
        angle = 2 * np.pi * (t - t.mean())[:, None] * freq
        a, b = [g(angle) * w[:, None] for g in (np.sin, np.cos)]
        a -= q @ (q.T @ a)
        b -= q @ (q.T @ b)
        a /= np.linalg.norm(a, axis=0)
        b -= a * np.sum(a * b, axis=0)
        b /= np.linalg.norm(b, axis=0)
        return a.T, b.T

    df = 1 / (12 * np.ptp(t))
    freq = np.arange(0.01, 1 / 1.5, df)
    a, b = basis(freq)
    score = (a @ residual) ** 2 + (b @ residual) ** 2
    j = score.argmax()

    def objective(f):
        return -sum(float((m @ residual)[0]) ** 2 for m in basis(np.array([f])))

    high = minimize_scalar(
        objective,
        bounds=(freq[j] - df, freq[j] + df),
        method="bounded",
        options={"xatol": 1.0e-12},
    )
    rng = np.random.default_rng(66921)
    _, groups = np.unique(d.night, return_inverse=True)
    null = []
    for _ in range(40):
        fake = (
            residual[:, None]
            * rng.choice([-1.0, 1.0], size=(1 + max(groups), 100))[groups]
        )
        null.extend(np.max((a @ fake) ** 2 + (b @ fake) ** 2, axis=0))
    # Same grid for each mock and the real comparison. Refined period for reporting only.
    return {
        "peak_days": 1 / high.x,
        "grid_delta_chi2": max(score),
        "trial_count": len(freq),
        "draws": len(null),
        "global_tail": (1 + np.sum(null >= max(score))) / (1 + len(null)),
    }


if __name__ == "__main__":
    d = data()
    for name, frame in [
        ("velocity", models(d)),
        ("seasons", seasons(d)),
        ("blind", pd.DataFrame([blind(d)])),
    ]:
        frame.to_csv("toi669_" + name + ".csv", index=False, float_format="%.10g")
        print(frame.round(5).to_string(index=False))
