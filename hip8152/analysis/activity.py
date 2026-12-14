"""Sensitivity of the fixed-clock RV fit to stellar activity and correlated noise."""

from join import table, esps, orbits
import numpy as np
import pandas as pd
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize


def model(d, proxies=False, tau=0, harmonics=False):
    t = d.BJD.to_numpy() - 2457000
    y = d.RVel.to_numpy()
    err = d.e_RVel.to_numpy()
    labels, idx = np.unique(d.Inst, return_inverse=True)
    phases = np.array([2 * np.pi * (t - e) / p for p, e in orbits])
    cols = list(np.eye(len(labels))[idx].T)
    if proxies:
        for col in ("SHK", "fwhm", "bis"):
            v = d[col]
            cols.append(((v - v.mean()) / v.std()).fillna(0).to_numpy())
    if harmonics:
        # Allow the two known orbits to have independent phases and second harmonics.
        for z in phases[:2]:
            cols.extend((np.cos(z), np.sin(2 * z), np.cos(2 * z)))
    X = np.column_stack([*cols, *(-np.sin(phases))])
    if tau:
        corr = np.exp(-abs(t[:, None] - t[None, :]) / tau)

    def objective(logsigma, report=False):
        V = np.diag(err**2 + np.exp(2 * logsigma[idx]))
        if tau:
            V += corr * np.exp(2 * logsigma[-1])
        chol = cho_factor(V)
        W = cho_solve(chol, X)
        A = X.T @ W
        beta = np.linalg.solve(A, W.T @ y)
        res = y - X @ beta
        value = (
            res @ cho_solve(chol, res)
            + 2 * np.log(np.diag(chol[0])).sum()
            + np.linalg.slogdet(A)[1]
        ) / 2
        if report:
            return dict(
                n=len(t),
                proxies=proxies,
                harmonics=harmonics,
                tau_days=tau,
                K=beta[-1],
                error=np.sqrt(np.linalg.inv(A)[-1, -1]),
                correlated_rms=np.exp(logsigma[-1]) if tau else 0,
            )
        return value

    count = len(labels) + int(tau > 0)
    f = minimize(
        objective, np.zeros(count), bounds=[(-6, 4)] * count, method="L-BFGS-B"
    )
    if not f.success:
        raise RuntimeError(f.message)
    return objective(f.x, True)


if __name__ == "__main__":
    hi, esp = table(), esps()
    both = pd.concat([hi, esp], ignore_index=True)
    common = pd.concat(
        [hi.dropna(subset=["SHK"]), esp.dropna(subset=["fwhm", "bis"])],
        ignore_index=True,
    )
    fits = [
        model(both),
        model(common),
        model(common, proxies=True),
        model(both, harmonics=True),
    ]
    for tau in (1, 3, 6, 10, 20, 40):
        fits.append(model(both, tau=tau))
        fits.append(model(common, proxies=True, tau=tau))
    out = pd.DataFrame(fits)
    print(out.round(4).to_string(index=False))
    out.to_csv("activity.csv", index=False)
