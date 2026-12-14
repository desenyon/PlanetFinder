"""Predict timing perturbations before using any measured timing residuals."""

import numpy as np
import pandas as pd
import rebound
from astropy.constants import GM_earth, GM_sun
from ground import hip
from scipy.optimize import brentq

STAR = 0.838
EARTH = (GM_earth / GM_sun).value
ORDER = ["short", "b", "c"]
CLOCK = np.array([hip[k][:2] for k in ORDER])
TREF = 1380.0
STEPS = [np.arange(int((4320 - e) / p) + 1) for p, e in CLOCK]
SCHEDULE = sorted((e + p * n, j, n) for j, (p, e) in enumerate(CLOCK) for n in STEPS[j])


def mass(k):
    def delta(m):
        return (2 * np.pi * GM_sun.value / (86400 * CLOCK[0, 0])) ** (1 / 3) * m / (
            STAR + m
        ) ** (2 / 3) - k

    return brentq(delta, 0, 1e-3, xtol=1e-16)


def integrate(k, initial, epsilon):
    sim = rebound.Simulation()
    sim.units = ("day", "AU", "Msun")
    sim.integrator = "ias15"
    sim.ri_ias15.epsilon = epsilon
    sim.add(m=STAR)
    for m, (period, epoch) in zip([mass(k), 7.39 * EARTH, 9 * EARTH], initial):
        f = np.pi / 2 + 2 * np.pi * (TREF - epoch) / period
        sim.add(primary=sim.particles[0], m=m, P=period, f=f)
    sim.move_to_com()
    e0 = sim.energy()
    times = [np.zeros(len(n)) for n in STEPS]
    for center, j, n in SCHEDULE:
        sim.integrate(center - TREF)
        # Observer along +y. Projected separation vanishes at x_star=x_planet.
        s = sim.copy()
        for _ in range(6):
            p = s.particles[j + 1] - s.particles[0]
            assert p.y > 0
            correction = -p.x / p.vx
            if abs(correction) < 1.0e-10:
                break
            s.integrate(s.t + correction)
        else:
            raise ArithmeticError("conjunction failed to converge")
        times[j][n] = s.t + TREF
    assert abs(sim.energy() / e0 - 1) < 1.0e-9
    return times


def model(k, epsilon=1.0e-9):
    # Circular osculating periods differ from the observed mean clocks.
    # Calibrate on the uniform predicted schedule without seeing real flux.
    start = CLOCK.copy()
    for _ in range(8):
        times = integrate(k, start, epsilon)
        errors = np.array([np.polyfit(n, t, 1) for n, t in zip(STEPS, times)]) - CLOCK
        if (
            max(abs(dp * n[-1]) + abs(de) for (dp, de), n in zip(errors, STEPS))
            < 2.0e-7
        ):
            break
        start -= errors
    else:
        raise ArithmeticError("mean periods failed to converge")
    return [(t - (e + n * p)) * 86400 for t, n, (p, e) in zip(times, STEPS, CLOCK)]


def predictions():
    zero = model(0)
    main = model(0.803)
    upper = model(1.13)
    refine = model(0.803, 1.0e-12)
    zfine = model(0, 1.0e-12)
    out = {}
    for j, name in enumerate(ORDER[1:], 1):
        d = main[j] - zero[j]
        check = refine[j] - zfine[j]
        diff = max(abs(d - check))
        print(
            name,
            len(d),
            "nominal RMS (s)",
            np.std(d),
            "max integrator discrepancy (s)",
            diff,
            flush=True,
        )
        assert diff < 0.01
        out[name] = pd.DataFrame(
            {
                "epoch": STEPS[j],
                "base_s": zero[j],
                "nominal_s": d,
                "upper_s": upper[j] - zero[j],
                "check_s": check,
            }
        )
    return out


if __name__ == "__main__":
    print("mass in Earth masses", mass(0.803) / EARTH, mass(1.13) / EARTH, flush=True)
    predictions()
