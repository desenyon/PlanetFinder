"""Fixed-clock velocity screen. The transit peaks were selected without using these RVs."""

import numpy as np
import pandas as pd
from survey_inputs import load, match


def residual(a, rhs):
    return rhs - a @ np.linalg.lstsq(a, rhs, rcond=None)[0]


def columns(t, instr, known):
    controls = [*np.eye(instr.max() + 1)[instr].T, (t - t.mean()) / 365.25]
    for p in known:
        angle = 2 * np.pi * (t - t.mean()) / p
        controls.extend([np.cos(angle), np.sin(angle)])
    return np.column_stack(controls)


def test(info, d, known, draws=100000, *, equal_nights=False):
    t = d.t.to_numpy()
    y = d.RVel.to_numpy()
    error = d.e_RVel.to_numpy()
    labels, inst = np.unique(d.Inst, return_inverse=True)
    nights, night = np.unique(d.night, return_inverse=True)
    controls = columns(t, inst, known)
    angle = 2 * np.pi * (t - info["epoch"]) / info["period"]
    orbit = -np.sin(angle)
    # Fit weights under the null. A positive excess variance is estimated
    # from robust residual scatter, separately for each instrument.
    weights = 1 / error
    if equal_nights:
        weights = 1 / np.sqrt(np.bincount(night)[night])
    for _ in range(0 if equal_nights else 3):
        raw = residual(controls * weights[:, None], y * weights) / weights
        for j in range(len(labels)):
            use = inst == j
            z = raw[use]
            scatter = 1.4826 * np.median(abs(z - np.median(z)))
            jitter2 = (
                max(0.0, scatter**2 - np.median(error[use] ** 2))
                if len(z) >= 5
                else 0.0
            )
            weights[use] = 1 / np.sqrt(error[use] ** 2 + jitter2)
    x = controls * weights[:, None]
    signal = residual(x, orbit * weights)
    norm = signal @ signal
    assert norm > 1e-12
    response = signal * weights / norm
    k = y @ response
    under_null = residual(x, y * weights)
    null_by_night = np.bincount(night, weights=signal * under_null / norm)
    np.testing.assert_allclose(null_by_night.sum(), k, rtol=1e-6, atol=1e-6)
    full = under_null - k * signal
    grouped = np.bincount(night, weights=signal * full / norm)
    scale = np.sqrt(
        len(nights) / (len(nights) - 1) * (len(t) - 1) / (len(t) - x.shape[1] - 1)
    )
    se = scale * np.linalg.norm(grouped)
    model = np.column_stack([x, orbit * weights])
    leave = []
    for i in range(len(nights)):
        use = night != i
        leave.append(np.linalg.lstsq(model[use], (y * weights)[use], rcond=None)[0][-1])
    rng = np.random.default_rng(21000000 + int(info["tic"]))
    count = 0
    for offset in range(0, draws, 2000):
        signs = (
            2
            * rng.integers(
                2, size=(min(2000, draws - offset), len(nights)), dtype=np.int8
            )
            - 1
        )
        count += np.sum(signs @ null_by_night >= k - 1.0e-10)
    tail = (count + 1) / (draws + 1)
    # Test the sign and numerical response to a 1 m/s perturbation at the
    # fixed phase. This does not estimate physical completeness.
    gain = (response @ (y + orbit)) - k
    assert abs(gain - 1) < 1e-6
    cosine = np.cos(angle)
    trial = np.column_stack([model, cosine * weights])
    free = np.linalg.lstsq(trial, y * weights, rcond=None)[0][-2:]
    return dict(
        **info,
        visits=len(t),
        nights=len(nights),
        known=len(known),
        instruments="+".join(labels),
        K_ms=k,
        cluster_ms=se,
        formal_ms=1 / np.sqrt(norm),
        K_cos_ms=free[1],
        leave_min=min(leave),
        leave_max=max(leave),
        tail=tail,
    )


def run():
    load()
    census, candidates, ctrls = match()
    survey = pd.DataFrame([test(*args) for args in candidates])
    survey["adjusted"] = np.minimum(1.0, survey["tail"] * len(survey))
    survey["flag"] = (
        (survey.K_ms > 0) & (survey.leave_min > 0) & (survey.adjusted < 0.01)
    )
    controls = pd.DataFrame([test(*args, draws=20000) for args in ctrls])
    print(survey.nsmallest(6, "tail").round(5).to_string(index=False))
    print(
        "controls", len(controls), sum(controls.K_ms > 0), sum(controls["tail"] < 0.01)
    )
    print(controls[controls.toi == 266].round(5).to_string(index=False))
    for name, table in [("hosts", census), ("screen", survey), ("controls", controls)]:
        table.to_csv("tks_" + name + ".csv", index=False, float_format="%.12g")


if __name__ == "__main__":
    run()
