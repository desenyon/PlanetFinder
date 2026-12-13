"""Kepler-334 diagnostic figure, including negative controls and model ambiguity."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter

from kfit import R, grid, np, pd, shape
from kpixel import K


def scenarios():
    rows = []
    for p in sorted(R.glob("tri_1000000_*csv")):
        a = pd.read_csv(p)
        planet = a.prob[a.scenario.isin(["TP", "PTP", "DTP"])].sum()
        secondary = a.prob[a.scenario == "STP"].sum()
        other = a.prob[a.scenario.isin(["NTP", "BTP"])].sum()
        binary = a.prob[a.scenario.str.contains("EB")].sum()
        assert np.isclose(planet + secondary + other + binary, 1)
        rows.append([p.stem.split("_")[2], planet, secondary, other, binary])
    f = pd.DataFrame(rows, columns="seed target companion unrelated binary".split())
    f.to_csv(R / "scenarios.csv", index=False)
    return f


if __name__ == "__main__":
    f = scenarios()
    blue = "#135c9e"
    red = "#bd542c"
    ink = "#12273b"
    teal = "#0f7769"
    muted = "#476079"
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "text.color": ink,
            "axes.labelcolor": muted,
            "xtick.color": muted,
            "ytick.color": muted,
            "axes.spines.right": False,
            "axes.spines.top": False,
            "axes.spines.left": False,
            "axes.edgecolor": "#c6d1dc",
            "axes.titleweight": "bold",
            "axes.titlelocation": "left",
            "axes.titlepad": 13,
        }
    )
    fig = plt.figure(figsize=(12.2, 8.1), facecolor="white")
    gs = fig.add_gridspec(
        2,
        2,
        left=0.076,
        right=0.975,
        top=0.801,
        bottom=0.13,
        hspace=0.67,
        wspace=0.34,
        height_ratios=[1.14, 1],
    )
    fig.text(
        0.053,
        0.95,
        "KEPLER   /   KIC 10130039                                   UNCONFIRMED SIGNAL",
        size=10,
        color=blue,
        weight="bold",
    )
    fig.text(0.053, 0.89, "A 3.145872-day dip near Kepler-334", size=23, weight="bold")
    fig.text(
        0.053,
        0.852,
        "The dip repeats in reserved data. The observations still allow an unresolved companion or an eclipsing binary.",
        size=11,
        color=muted,
    )
    b = pd.read_csv(R / "sc_binned.csv")
    m = pd.read_csv(R / "models.csv").query('sample=="mix"').iloc[0]
    a = fig.add_subplot(gs[0, 0])
    a.set_title("A short dip in the one-minute data")
    a.axhline(0, color="#b9c9d7", lw=1)
    a.errorbar(
        b.t * 60,
        b.y,
        b["sem"],
        fmt="o",
        ms=4,
        color=blue,
        ecolor="#82acd1",
        lw=1.3,
        label="6-minute bins",
    )
    prof, t14 = shape([m.delta, m.dr, m.k, m.b])
    a.plot(grid * 60, -prof, color=red, lw=2, label="Transit fit")
    a.set(
        xlim=(-92, 92),
        xlabel="Minutes from fitted midpoint",
        ylabel="Relative flux (ppm)",
        xticks=[-90, -60, -30, 0, 30, 60, 90],
    )
    a.legend(frameon=False, ncol=2, fontsize=9, loc="lower center")
    a.set_ylim(-146, 76)
    a = fig.add_subplot(gs[0, 1])
    a.set_title("The prediction held in quarters 14–17")
    d = (
        pd.read_csv(R / f"{K}_depths.csv")
        .query("col=='PDCSAP_FLUX' and scale==1")
        .set_index("group")
    )
    for i, (key, lab) in enumerate(
        zip(
            ["first", "test", "even", "odd", "opposite"],
            ["Q1–13", "Q14–17", "Even", "Odd", "Half orbit"],
        )
    ):
        row = d.loc[key]
        color = teal if i == 1 else blue if i < 4 else muted
        a.errorbar(row.dep, 4 - i, xerr=row.err, fmt="o", color=color, capsize=4, lw=2)
        a.text(
            96, 4 - i, f"{row.dep:.0f} ± {row.err:.0f}", va="center", ha="right", size=9
        )
    a.axvline(0, color="#bdcddb", lw=1)
    a.set(
        ylim=(-0.52, 4.55),
        xlim=(-27, 98),
        yticks=range(5),
        yticklabels=["Half orbit", "Odd", "Even", "Q14–17", "Q1–13"],
        xticks=[-20, 0, 20, 40, 60, 80],
        xlabel="Depth at frozen timing (ppm)",
    )
    a = fig.add_subplot(gs[1, 0])
    a.set_title("No comparable dip at shifted times")
    c = pd.read_csv(R / f"{K}_controls.csv")
    a.plot(c.frac, c.dep, color="#5889b0", lw=1)
    a.scatter([0], [58.41], color=red, s=42, zorder=4)
    a.text(0.045, 55, "Measured depth 58 ppm", size=10, color=red)
    a.set(
        xlim=(-0.025, 1),
        ylim=(-23, 70),
        xlabel="Timing shift as a fraction of one orbit",
        ylabel="Aperture depth (ppm)",
    )
    a = fig.add_subplot(gs[1, 1])
    a.set_title("Which source explains the dip?")
    g = f.iloc[:3]
    for i, (key, lab, color) in enumerate(
        [
            ("companion", "Planet on a companion", teal),
            ("target", "Planet on target", blue),
            ("binary", "Eclipsing binary", red),
            ("unrelated", "Other planet", muted),
        ]
    ):
        x = g[key].mean()
        a.barh(3 - i, x, height=0.44, color=color)
        a.text(0.005, 3 - i + 0.32, lab, fontsize=9)
        a.text(x + 0.012, 3 - i, f"{100 * x:.1f}%", va="center", fontsize=9)
    a.xaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    a.set(
        yticks=[],
        ylim=(-0.5, 3.79),
        xlim=(0, 0.6),
        xlabel="Mean model weight across three simulations",
    )
    for ax in fig.axes:
        ax.tick_params(axis="both", length=0, pad=5)
    fig.text(
        0.053,
        0.04,
        "Kepler Q1–17  •  Error bars show formal 1σ uncertainties. TRICERATOPS uses Q12–17 short cadence, WIYN and Palomar imaging and a Gaia field model.",
        size=9,
        color=muted,
    )
    fig.savefig(R / "kepler334.png", dpi=165)
    fig.savefig(R / "thumb.png", dpi=82)
