import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np, pandas as pd
from astropy.io import fits
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import AsinhNorm
from matplotlib.lines import Line2D
from pathlib import Path

ink = "#122944"
teal = "#007562"
muted = "#455e74"
blue = "#3770ad"
orange = "#ad4422"
grid = "#d4dfe6"
mpl.rcParams.update(
    {
        "font.size": 9,
        "font.family": "DejaVu Sans",
        "text.color": ink,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.labelcolor": muted,
        "xtick.color": muted,
        "ytick.color": muted,
        "axes.edgecolor": grid,
        "pdf.fonttype": 42,
    }
)


def label(x, y, s, sz=10, c=muted, b=False):
    return fig.text(
        x,
        y,
        s,
        fontsize=sz,
        weight="bold" if b else "normal",
        color=c,
        va="top",
        linespacing=1.45,
    )


def page(n, title, sub):
    global fig
    fig = plt.figure(figsize=(8.5, 11))
    label(0.077, 0.952, "PLANETFINDER    /    PUBLIC ARCHIVE ANALYSIS", 9, teal, True)
    label(0.69, 0.952, f"14 DEC 2026      /      0{n}", 9, teal, True)
    label(0.077, 0.913, title, 19.6, ink, True)
    label(0.077, 0.862, sub, 10.3)


def footer(s):
    label(0.077, 0.056, s, 8)
    pdf.savefig(fig)
    plt.close(fig)


def para(y, title, s):
    label(0.077, y, title, 12, ink, True)
    label(0.077, y - 0.034, s)


def link(y, s, url):
    l = label(0.077, y, s, 9.6, teal, True)
    l.set_url(url)


with PdfPages(
    "HIP-8152-validation.pdf",
    metadata={"Title": "HIP 8152 • A statistical test of the 5.839-day signal"},
) as pdf:
    page(
        1,
        "Strong evidence for a third planet at HIP 8152",
        "The 5.839-day signal passes the published TRICERATOPS statistical validation thresholds.\nTwo spectrographs also favor motion in phase with the dips. The velocity evidence is tentative.",
    )
    for x, num, s in [
        (0.077, "20", "usable transits"),
        (0.343, "187 ± 28 ppm", "TESS depth"),
        (0.672, "0.084%", "modeled false positives"),
    ]:
        label(x, 0.782, num, 17, teal, True)
        label(x, 0.745, s, 9)
    d = pd.read_csv("hipshort.csv")
    ax = fig.add_axes([0.145, 0.464, 0.75, 0.218])
    ax.errorbar(
        d.x,
        d.y * 1e6,
        d.err * 1e6,
        fmt="o",
        ms=3.8,
        color=ink,
        ecolor="#94abba",
        lw=0.8,
    )
    ax.axhline(0, color=muted, lw=0.65, ls="--")
    x = np.linspace(-4.5, 4.5, 600)
    ax.plot(
        x,
        -187.1 * np.clip(0.5 + (0.5 * 3.3114 - abs(x)) / (0.16 * 3.3114), 0, 1),
        lw=2,
        color=teal,
    )
    ax.set(
        xlim=(-4.5, 4.5),
        xlabel="Hours from the predicted transit center",
        ylabel="Relative brightness (ppm)",
    )
    ax.grid(axis="y", color=grid, alpha=0.65)
    label(
        0.145,
        0.402,
        "Ten-minute averages with nominal errors. The green line is the fixed transit template.",
        8.5,
    )
    para(
        0.349,
        "A repeatable dip across five TESS sectors",
        "The first three sectors gave 204 ± 33 ppm. The last two gave 143 ± 54 ppm. Odd and even\nevents agree within their uncertainties. Half an orbit later the depth was −26 ± 29 ppm.\nThe full fit allows for extra scatter measured at shifted times. All five sectors were previously\nexamined, so the split is a retrospective check.",
    )
    para(
        0.199,
        "What statistical validation means here",
        "Under the tested astrophysical explanations, a planet transiting HIP 8152 is strongly favored.\nInstrument artifacts are outside that model. Earlier researchers reported this same signal.\nThis independent analysis does not establish discovery priority or an official planet designation.",
    )
    footer(
        "TIC 164767175   •   TOI-266   •   NASA TESS / MAST   •   Sectors 3, 30, 97, 107 and 108"
    )
    page(
        2,
        "High-resolution images change the result",
        "The analysis compares transiting planets with eclipsing binaries, blended stars and planets\ntransiting a different star. Imaging limits how much light an unseen companion could contribute.",
    )
    h = fits.open("raw/79274.fits")
    z = h[0].data
    w = h[0].header["PIXSCL"] * 128
    ax = fig.add_axes([0.078, 0.57, 0.305, 0.229])
    ax.imshow(
        z,
        cmap="magma",
        origin="lower",
        extent=[-w, w, -w, w],
        norm=AsinhNorm(0.003, vmin=-0.005, vmax=1),
    )
    ax.plot([-0.99, -0.49], [-1.12] * 2, lw=2, color="white")
    ax.text(-0.74, -1, "0.5″", color="white", ha="center", size=8)
    ax.axis("off")
    label(0.079, 0.552, "Gemini North  •  832 nm  •  15 Oct 2019", 8)
    a = pd.read_csv("trials.csv")
    a = a[a.key == "hip"]
    ax = fig.add_axes([0.58, 0.587, 0.329, 0.188])
    tags = ["main", "palomar", "wiyn", "none"]
    for j, key in enumerate(tags):
        v = a[a.variant == key]
        if key != "none":
            v = v[v.N == 500000]
        y = v.FPP.values * 100
        ax.scatter(
            y,
            np.full(len(y), 3 - j),
            s=16,
            color=teal if key != "none" else orange,
            alpha=0.66,
        )
    ax.axvline(1.5, color=ink, ls="--", lw=1.3)
    ax.set(
        xlim=(-0.05, 2.85),
        ylim=(-0.55, 3.55),
        yticks=[0, 1, 2, 3],
        yticklabels=["No imaging", "WIYN", "Palomar", "Gemini"],
        xlabel="False-positive probability (%)",
    )
    label(0.58, 0.544, "Dashed line at the 1.5% threshold", 8)
    para(
        0.478,
        "The baseline result survives alternative assumptions",
        "Ten runs of 500,000 draws per scenario gave a mean false-positive probability of 0.084%.\nPalomar alone gave 0.124% and WIYN alone gave 0.478%. With no imaging, the mean rose\nto 2.27%. No catalog neighbor supplied enough modeled aperture flux to reproduce the dip.\nThe resulting nearby-star probability of zero is conditional on the catalog and flux model.",
    )
    para(
        0.32,
        "One early sector shifts the apparent source",
        "The simple pixel fit peaked 24.3″ away. Accounting for shared detector noise moved the peak\nto 4.5″ from HIP 8152, near the 95th percentile for simulated on-target dips. Omitting Sector 3\ngave a 6″ offset and 0.117% modeled false positives. The nearest other Gaia DR4 source\nbrighter than G = 21 was 67.3″ away. The dependence on pixel weighting remains a caveat.",
    )
    para(
        0.164,
        "The imaging test has limits",
        "The filters approximate TESS and K passbands. The simulations assume a stellar population\nand orbital priors. Their probabilities do not measure the chance of every possible artifact.",
    )
    footer(
        "Gemini / ExoFOP file 79274   •   Sensitivity tables 79275, 6142 and 61273   •   ESA/Gaia/DPAC"
    )
    page(
        3,
        "Two independent velocity datasets",
        "The model uses the transit timing to predict the direction of the star’s motion. It fits the two\nknown planets simultaneously and gives each instrument a separate offset and noise level.",
    )
    ax = fig.add_axes([0.143, 0.535, 0.76, 0.235])
    a = pd.read_csv("rv_plot.csv")
    for key, c in [("ESPRESSO", teal), ("HIRES", blue)]:
        v = a[a.instr == key]
        ax.scatter(v.phase, v.partial, s=13, color=c, alpha=0.63, label=key)
    x = np.linspace(-0.5, 0.5, 260)
    ax.plot(x, -0.803 * np.sin(2 * np.pi * x), color=ink, lw=2, label="Fixed-phase fit")
    ax.axhline(0, lw=0.8, color=muted, ls=":")
    ax.set(
        xlim=(-0.51, 0.51),
        xlabel="Orbital phase, with the predicted transit at zero",
        ylabel="Residual velocity (m/s)",
    )
    ax.legend(
        ncol=3, loc="upper left", bbox_to_anchor=(0, 1.08), frameon=False, fontsize=8
    )
    ax.grid(axis="y", color=grid, alpha=0.7)
    label(
        0.143,
        0.474,
        "All 120 measurements, after removing the known planets and instrument offsets.",
        8.5,
    )
    for j, (n, x, y) in enumerate(
        [
            ("Keck / HIRES", "94", "0.99 ± 0.51 m/s"),
            ("VLT / ESPRESSO", "26", "0.68 ± 0.43 m/s"),
            ("Combined", "120", "0.80 ± 0.32 m/s"),
        ]
    ):
        pos = 0.421 - j * 0.037
        label(0.084, pos, n, 10, ink, j == 2)
        label(0.412, pos, x + " velocities", 10, ink, j == 2)
        label(0.688, pos, y, 10, teal, j == 2)
    para(
        0.284,
        "The velocities favor the predicted direction of motion",
        "The joint amplitude is 2.49 times its formal error. Omitting any one observing night gave\n0.69–0.92 m/s. A quadratic trend lowered the estimate to 0.63 ± 0.33 m/s. Fitting stellar activity indicators\ngave 0.91 ± 0.33 m/s. Models with correlated noise gave 0.75–0.89 m/s before activity corrections.",
    )
    para(
        0.153,
        "The mass remains uncertain",
        "Assuming an edge-on circular orbit and a 0.838-solar-mass star gives roughly 2.0 ± 0.8\nEarth masses. This is a conditional estimate. The velocities alone cannot confirm the planet.",
    )
    footer(
        "Polanski et al. 2024   •   ESO ESPRESSO reduced spectra   •   Known orbital clocks from Hobson et al. 2026"
    )
    page(
        4,
        "Evidence, limits and prior reports",
        "The 5.839-day HIP 8152 signal has the strongest combined case in this analysis. The tests do\nnot establish a new discovery for PlanetFinder. HIP 8152 b and c are already cataloged.",
    )
    para(
        0.777,
        "An independent transit search",
        "Five distinct CHEOPS visits missed the predicted windows. All 32 time-matched Las Cumbres\nrecords were calibration exposures. The independent support here comes from stellar velocities\nand imaging. The repeating transit photometry comes from TESS.",
    )
    para(
        0.644,
        "Comparison with TOI-5034",
        "The 13.375-day signal passed the baseline model. Raising photometric noise by 50% increased\nits nearby-star probability from 0.037% to 0.540%, above the 0.1% limit. The 4.705-day signal\nhad a 19.0% baseline false-positive probability. Neither is used to strengthen the HIP 8152 case.",
    )
    para(
        0.511,
        "How to interpret the thresholds",
        "Giacalone et al. use false-positive probability below 1.5% and nearby false-positive probability\nbelow 0.1%. The criteria were developed on vetted TESS objects of interest. Applying them to\nan additional, previously reported signal requires separate checks for instrumental artifacts.",
    )
    label(0.077, 0.372, "Selected sources and public records", 12, ink, True)
    for i, (s, url) in enumerate(
        [
            (
                "Giacalone et al.  •  TRICERATOPS criteria",
                "https://doi.org/10.3847/1538-3881/abc6af",
            ),
            (
                "NASA Exoplanet Archive  •  HIP 8152",
                "https://exoplanetarchive.ipac.caltech.edu/overview/HIP%208152",
            ),
            (
                "ExoFOP  •  TIC 164767175 imaging and follow-up",
                "https://exofop.ipac.caltech.edu/tess/target.php?id=164767175",
            ),
            (
                "VizieR  •  Keck velocities from Polanski et al.",
                "https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/ApJS/272/32",
            ),
            (
                "ESO Science Archive  •  ESPRESSO data products",
                "https://archive.eso.org/scienceportal/home",
            ),
            (
                "Earlier candidate report  •  Zenodo 24422474",
                "https://doi.org/10.5281/zenodo.24422474",
            ),
            (
                "Earlier statistical analysis  •  Zenodo 24923376",
                "https://doi.org/10.5281/zenodo.24923376",
            ),
            (
                "Earlier TOI-5034 report  •  Zenodo 24891547",
                "https://doi.org/10.5281/zenodo.24891547",
            ),
        ]
    ):
        link(0.329 - i * 0.029, s, url)
    footer(
        "The accompanying local archive includes source URLs, checksums, analysis code and derived measurements."
    )
