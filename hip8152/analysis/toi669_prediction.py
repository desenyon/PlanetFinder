"""How surprising is the weakest season? Simulate entire nights and refit each fold."""

import numpy as np
import pandas as pd
from scipy.linalg import solve_triangular
from toi669_inputs import P
from toi669_rv import curves, data


def predictive(t, x, y, noise):
    pred = []
    groups = np.r_[0, np.cumsum(np.diff(t) > 50)]
    for j in np.unique(groups):
        i = groups == j
        # Conditional Gaussian prediction with a flat prior on linear terms.
        r = noise[i][:, ~i] @ np.linalg.inv(noise[~i][:, ~i])
        v = noise[i][:, i] - r @ noise[~i][:, i]
        train = np.linalg.solve(noise[~i][:, ~i], x[~i])
        cov = np.linalg.inv(train.T @ x[~i])
        design = x[i] - r @ x[~i]
        fitted = (r + design @ cov @ train.T) @ y[~i]
        total = v + design @ cov @ design.T
        errors = solve_triangular(np.linalg.cholesky(total), y[i] - fitted, lower=True)
        pred.append(-0.5 * (np.sum(errors**2, axis=0) + np.linalg.slogdet(total)[1]))
    return np.array(pred)


def evaluate():
    d = data()
    t = d.t.to_numpy()
    x, z, _ = curves(d)
    full = np.column_stack([x, z])
    y = d.RVel.to_numpy()
    rng = np.random.default_rng(124573851)
    dt = t[:, None] - t
    rows = []
    for name, kernel in [
        ("white", 0.0),
        (
            "fourth",
            4
            * np.exp(
                -0.5 * (dt / (6 * P)) ** 2 - 8 * np.sin(np.pi * dt / (4 * P)) ** 2
            ),
        ),
        ("exact100", 4 * np.exp(-0.5 * (dt / 100) ** 2) * np.cos(2 * np.pi * dt / P)),
    ]:
        noise = np.diag(d.e_RVel.to_numpy() ** 2 + 2**2) + kernel
        mock = np.linalg.cholesky(noise) @ rng.normal(size=(len(y), 10000))
        # Both designs contain the offsets, drift and b terms, so their
        # unknown values cancel from this predictive comparison.
        tests = np.column_stack([y, mock, mock + 2.711 * z[:, None]])
        improvement = predictive(t, full, tests, noise) - predictive(t, x, tests, noise)
        observed, null, planet = np.split(improvement, [1, 10001], axis=1)
        if name == "white":
            earlier = pd.read_csv("toi669_seasons.csv").delta_predictive_loglike
            np.testing.assert_allclose(observed[:, 0], earlier, atol=1e-7)
        observed = observed[:, 0]
        rows.append(
            {
                "model": name,
                "positive_seasons": sum(observed > 0),
                "total_log_gain": sum(observed),
                "worst_log_gain": min(observed),
                "null_tail": (1 + np.sum(null.sum(axis=0) >= sum(observed))) / 10001,
                "planet_worst_tail": (1 + np.sum(planet.min(axis=0) <= min(observed)))
                / 10001,
                "planet_recovery": (
                    planet.sum(axis=0) > np.quantile(null.sum(axis=0), 0.99)
                ).mean(),
            }
        )
    return pd.DataFrame(rows)


if __name__ == "__main__":
    tab = evaluate()
    print(tab.to_string(index=False))
    tab.to_csv("toi669_prediction.csv", index=False, float_format="%.10g")
