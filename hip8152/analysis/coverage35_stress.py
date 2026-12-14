"""Post-screen sensitivity to duration, known eclipse overlap and off-phase matches."""

import numpy as np
import pandas as pd
from coverage35 import combine, fit
from coverage35_inputs import eclipse_windows, inventory, lightcurve
from toi669_inputs import shape


def run():
    tests, inputs, x, planets = inventory()
    physics = pd.read_csv("coverage35_physics.csv")
    trials = []
    details = []
    for star in physics.itertuples():
        sig = tests[(tests.tic == star.tic) & (abs(tests.p - star.p) < 1e-8)].iloc[0]
        known = planets[planets.tic == star.tic].iloc[0]
        obs = inputs[inputs.tic == star.tic]
        windows = list(eclipse_windows(x, planets, star.tic))
        # Compare exactly the same fixed periods without selecting a new peak.
        for mode, h, extra in [
            ("original", sig.h, 0),
            ("circular", star.circular_h, 0),
            ("wider_mask", sig.h, 0.75),
        ]:
            data = {}
            for visit in obs.itertuples():
                _, _, _, lc = lightcurve(
                    visit, [(p, e, d + 2 * extra, phi) for p, e, d, phi in windows]
                )
                data[visit.obs_id] = lc
            results = []
            for fraction in np.arange(200) / 200 if mode == "original" else [0.0]:
                clock = (sig.p, sig.t0 + fraction * sig.p, h)
                rows = []
                for key, lc in data.items():
                    row = fit(lc, clock, sig.ppm)
                    if row is None:
                        continue
                    rows.append(
                        dict(
                            **row, ppm=sig.ppm, error=max(row["formal"], row["cluster"])
                        )
                    )
                    if fraction == 0:
                        for k in row["events"].split("|"):
                            tc = sig.t0 + sig.p * int(k)
                            offset = (
                                (tc + 2457000 - known.pl_tranmid) % known.pl_orbper
                                - known.pl_orbper / 2
                            ) * 24
                            tt = lc[1]
                            at_event = shape(tt, clock) > 0
                            details.append(
                                {
                                    "tic": sig.tic,
                                    "obs": key,
                                    "mode": mode,
                                    "k": k,
                                    "secondary_offset_h": offset,
                                    "central_samples": sum(
                                        at_event & (abs(tt - tc) * 24 < h * 0.15)
                                    ),
                                }
                            )
                if rows:
                    results.append(
                        dict(fraction=fraction, **combine(pd.DataFrame(rows)))
                    )
            tab = pd.DataFrame(results)
            common = {"tic": sig.tic, "mode": mode, "h": h}
            if not len(tab) or tab.fraction.iloc[0] != 0:
                trials.append(dict(**common, n=0))
                continue
            first = tab.iloc[0].to_dict()
            # Descriptive ranks. Adjacent phase offsets overlap and are correlated.
            matched = tab[tab.n >= first["n"]]
            trials.append(
                dict(
                    **common,
                    **first,
                    offsets=len(matched) - 1,
                    as_high=sum(matched.z >= first["z"]) - 1,
                )
            )
    for name, rows in [("stress", trials), ("centers", details)]:
        table = pd.DataFrame(rows)
        print(table.round(3).head(10).to_string(index=False))
        table.to_csv("coverage35_" + name + ".csv", index=False, float_format="%.12g")


if __name__ == "__main__":
    run()
