"""Four replacement figures at the same physical width. Input path is repository-relative."""

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl

mpl.use("Agg")
from matplotlib import pyplot as plt, colors, ticker
from matplotlib.patches import Rectangle, Ellipse
from matplotlib.lines import Line2D
import json

M = Path("manifests/final_catalogue_20261208")
O = Path("manifests/aj25")
F = Path("figures/aj25")
blue, red, teal, ink = "#185584", "#b84c15", "#006e68", "#172431"
mpl.rcParams.update(
    {
        "font.family": "STIXGeneral",
        "mathtext.fontset": "stix",
        "font.size": 9,
        "axes.titlesize": 9.5,
        "axes.labelsize": 9,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "legend.fontsize": 8.5,
        "axes.linewidth": 0.58,
        "xtick.major.width": 0.55,
        "ytick.major.width": 0.55,
        "axes.edgecolor": ink,
        "text.color": ink,
        "axes.labelcolor": ink,
        "xtick.color": ink,
        "ytick.color": ink,
        "pdf.fonttype": 42,
        "axes.spines.top": False,
        "axes.spines.right": False,
    }
)


def save(f, k):
    for ext in ["pdf", "png"]:
        f.savefig(F / (k + "." + ext), dpi=360, facecolor="white")
    plt.close(f)


def legend(f, ls, y):
    f.legend(
        handles=ls,
        ncol=len(ls),
        loc="center",
        bbox_to_anchor=(0.5, y),
        frameon=False,
        columnspacing=2,
        handletextpad=0.5,
    )


def err(a, x, y, l, h, col, m):
    a.hlines(y, l, h, color=col, lw=1.1)
    a.vlines([l, h], y - 0.053, y + 0.053, color=col, lw=0.7)
    a.plot(x, y, m, color=col, mec="white", mew=0.4, ms=4.6)


def f4():
    t = pd.read_csv(M / "manuscript_physical_pairs.csv").iloc[[0, 1, 3, 8, 5, 7, 6]]
    f = plt.figure(figsize=(7, 3.18))
    titles = [
        "Ordinary dwarfs",
        "Metal-poor dwarfs",
        "Giants, 5–10 kpc",
        "NGC 6362",
        "M13",
        "M92",
        "M30",
    ]
    yy = [7, 6, 5, 3, 2, 1, 0]
    panels = [
        (0.249, 0.27, "Median " + r"$\Delta\mu$ (mag)", (-3.15, 1.35)),
        (0.563, 0.192, r"$|\Delta\mu|>1$ mag (%)", (-3, 103)),
        (0.80, 0.19, r"$\Delta\ln p$ (nat)", (-0.64, 1.24)),
    ]
    for j, (left, width, xlabel, xlim) in enumerate(panels):
        ax = f.add_axes([left, 0.155, width, 0.709])
        ax.set(xlim=xlim, ylim=(-0.5, 7.65), yticks=[], xlabel=xlabel)
        ax.spines["left"].set_visible(False)
        if j == 0:
            ax.set_xticks([-3, -2, -1, 0, 1])
            for y, name, n in zip(yy, titles, t.n):
                for x, s in [(-0.38, name), (-0.022, f"{n:,}")]:
                    ax.text(
                        x,
                        y,
                        s,
                        va="center",
                        ha="right",
                        transform=ax.get_yaxis_transform(),
                        size=8.6,
                    )
            for y, s in [(8.05, "Field stars"), (4, "Cluster lower main sequence")]:
                ax.text(
                    -0.87,
                    y,
                    s,
                    va="center",
                    ha="left",
                    transform=ax.get_yaxis_transform(),
                    weight="bold",
                    size=9,
                )
            ax.text(
                -0.023,
                8.05,
                "N",
                va="center",
                ha="right",
                transform=ax.get_yaxis_transform(),
                style="italic",
            )
        elif j == 1:
            ax.set_xticks([0, 25, 50, 75, 100])
        else:
            ax.set_xticks([-0.5, 0, 0.5, 1])
        ax.axvline(0, color="#77848c", lw=0.65, ls="--")
        ax.axhline(4, color="#bcc6ca", lw=0.55)
        for y, (_, r) in zip(yy, t.iterrows()):
            if j < 2:
                for label, dy, col, m in [
                    ("A", 0.145, blue, "o"),
                    ("B", -0.145, red, "s"),
                ]:
                    k = label + ["_bias", "_tail"][j]
                    x, lo, hi = (r[k + s] * [1, 100][j] for s in ["", "_lo", "_hi"])
                    err(ax, x, y + dy, lo, hi, col, m)
            else:
                err(ax, r.score_gain, y, r.score_gain_lo, r.score_gain_hi, teal, "D")
    legend(
        f,
        [
            Line2D([], [], marker=m, color=c, lw=1, ms=4, label=l)
            for m, c, l in [
                ("o", blue, "Empirical colours"),
                ("s", red, "Physical posterior"),
                ("D", teal, "Log score: physical minus empirical"),
            ]
        ],
        0.958,
    )
    save(f, "Fig04")


def f5():
    t = pd.read_csv(M / "prior_source_response.csv.gz")
    w = t.weight.to_numpy()
    h = np.load(M / "prior_examples.npz")
    details = pd.read_csv(M / "prior_examples.csv")
    assert len(t) == 1024 and np.isclose(w.sum() ** 2 / (w @ w), 104.1759759)
    f, axes = plt.subplots(2, 2, figsize=(7, 4.62))
    f.subplots_adjust(
        left=0.089, bottom=0.10, top=0.865, right=0.979, wspace=0.25, hspace=0.57
    )
    labels = [
        ("Ppop", "Broader ages and metallicities", red, "-", 1.55),
        ("Phalf", "Half halo density", blue, "--", 1.1),
        ("Pdouble", "Twice halo density", teal, ":", 1.35),
    ]
    legend(
        f,
        [Line2D([], [], label=l, color=c, ls=s, lw=lw) for _, l, c, s, lw in labels],
        0.967,
    )
    event = np.zeros(len(w), bool)
    trace = []
    for j, (ax, k, title, xlab, cut, low, high) in enumerate(
        zip(
            axes[0],
            ["mu50", "far"],
            ["(a)  Distance shift", "(b)  Distant probability"],
            [r"$|\Delta\mu_{50}|$ (mag)", r"$|\Delta P(d\geq 5\ {\rm kpc})|$"],
            [0.5, 0.2],
            [0.001, 0.00001],
            [20, 1],
        )
    ):
        ax.set(
            xlim=(low, high),
            xscale="log",
            ylim=(0, 101),
            xlabel=xlab,
            yticks=[0, 25, 50, 75, 100],
        )
        ax.set_title(title, loc="left", pad=3)
        ax.axvline(cut, color="#697075", ls="--", lw=0.7)
        ax.text(cut * 0.83, 90, f"{cut:.2f}", ha="right", size=8)
        if not j:
            ax.set_ylabel("Weighted fraction above (%)")
        for name, _, c, s, lw in labels:
            x = abs(t[name + "_" + k] - t["P0_" + k]).to_numpy()
            event |= x >= cut
            idx = np.argsort(x)
            xx = x[idx]
            yy = np.cumsum(w[idx][::-1])[::-1] / w.sum() * 100
            m = xx >= low
            ax.step(
                np.r_[low, xx[m], high],
                np.r_[yy[m][0], yy[m], 0],
                where="pre",
                c=c,
                ls=s,
                lw=lw,
            )
            trace.append([name, k, np.average(x >= cut, weights=w)])
    assert np.array_equal(event, t.sensitive) and np.isclose(
        np.average(event, weights=w), 0.43268367166447047
    )
    pd.DataFrame(trace, columns=["scenario", "quantity", "marginal_rate"]).to_csv(
        O / "marginals.csv", index=False
    )
    for j, ax in enumerate(axes[1]):
        ax.set_title(
            ["(c)  Within the high-gravity branch", "(d)  Change of dominant branch"][
                j
            ],
            loc="left",
            pad=4,
        )
        e = h["edges"]
        for i, (c, ls) in enumerate([(blue, "--"), (red, "-")]):
            r = details.iloc[j * 4 + i]
            mass = h["pdf"][j, i]
            assert np.isclose(mass.sum(), 1)
            ax.stairs(mass / np.diff(e), e, color=c, ls=ls, lw=1.05)
            ax.axvline(r.mu50, ls=ls, color=c, lw=0.65, alpha=0.8)
            ax.text(
                0.97 if not j else 0.03,
                0.91 - i * 0.13,
                ("Baseline" if not i else "Broader")
                + r"  $P_{\rm high}$ = "
                + f"{r.p_high_gravity:.3f}",
                ha="right" if not j else "left",
                transform=ax.transAxes,
                color=c,
                fontsize=8,
            )
        ax.set(xlabel=r"Distance modulus $\mu$ (mag)", xlim=[(10, 16.2), (3, 21)][j])
        if j:
            ax.set_yscale("log")
            ax.set_ylim(0.0001, 10)
            ax.set_ylabel(r"Density (mag$^{-1}$)")
            ax.set_xticks([4, 8, 12, 16, 20])
        else:
            ax.set_ylim(0, 1.27)
            ax.set_ylabel(r"Density (mag$^{-1}$)")
    save(f, "Fig05")


def f6():
    z = np.load(M / "distance_selection_matrices.npz")
    assert z["definitions"][3] == "integrated_reference_and_prediction"
    t = pd.read_csv(M / "distance_selection_response.csv")
    x = z["specdis_empirical_forward"][3]
    np.testing.assert_allclose(x[[0, 1, 4, 3]].sum(2), 1, atol=1e-9)
    f = plt.figure(figsize=(7, 6.65))
    labels = ["0–0.5", "0.5–1", "1–2", "2–5", "5–10", "10–20", "20–50", "≥50"]
    cmap = mpl.colormaps["Blues"].resampled(512).copy()
    cmap.set_bad("#93979a")
    norm = colors.PowerNorm(0.45, 0, 1)
    for j, (k, title) in enumerate(
        zip(
            [0, 1, 4, 3],
            ["Ordinary dwarfs", "Metal-poor dwarfs", "Intermediate gravity", "Giants"],
        )
    ):
        ax = f.add_axes(
            [0.124 + 0.414 * (j % 2), 0.627 - 0.365 * (j // 2), 0.345, 0.309]
        )
        data = x[k].T
        im = ax.imshow(
            data,
            origin="lower",
            cmap=cmap,
            norm=norm,
            interpolation="nearest",
            aspect="auto",
        )
        ax.set_xticks(
            range(8),
            labels if j >= 2 else [""] * 8,
            rotation=45,
            ha="right",
            rotation_mode="anchor",
        )
        ax.set_yticks(range(9), labels + ["No PDF"] if j % 2 == 0 else [""] * 9)
        ax.tick_params(length=2, pad=2)
        ax.set_title("(" + chr(97 + j) + ")  " + title, loc="left", pad=4)
        if k in (0, 1, 3):
            tag = str(z["population"][k]) + (
                "_reference_5_10_assigned_below_2"
                if k == 3
                else "_reference_below_2_assigned_5_10"
            )
            estimate = (
                t.query(
                    "reference=='specdis' and scenario=='empirical' and response==@tag"
                )
                .iloc[0]
                .estimate
            )
            ax.text(
                0.99,
                1.022,
                f"{estimate*100:.2f}%" + (" inward" if k == 3 else " outward"),
                transform=ax.transAxes,
                ha="right",
                color=red,
                size=8.5,
            )
        for i in range(8):
            ax.add_patch(
                Rectangle(
                    (i - 0.5, i - 0.5), 1, 1, fill=False, ec="#56656c", lw=0.42, ls="--"
                )
            )
        ax.axhline(7.5, color=ink, lw=0.55)
        yy, xx = np.where(data == 0)
        ax.scatter(xx, yy, color="#95a1ab", s=2, marker="x", lw=0.5)
        ax.add_patch(Rectangle((3.5, -0.47), 1, 2.97, fill=False, ec=red, lw=1.1))
        ax.add_patch(Rectangle((-0.47, 3.5), 2.97, 1, fill=False, ec=red, lw=1.1))
    cb = f.colorbar(
        im,
        cax=f.add_axes([0.909, 0.322, 0.016, 0.56]),
        ticks=[0, 0.01, 0.05, 0.1, 0.25, 0.5, 0.75, 1],
    )
    cb.ax.set_yticklabels(["0", "1", "5", "10", "25", "50", "75", "100"])
    cb.set_label("Assigned probability (%)")
    f.text(0.012, 0.61, "Assigned distance (kpc)", rotation=90, va="center")
    f.text(0.5, 0.177, "Reference distance (kpc)", ha="center")
    ax = f.add_axes([0.202, 0.077, 0.66, 0.068])
    ax.set(
        xlim=(40, 59),
        ylim=(-0.5, 2.5),
        yticks=[2, 1, 0],
        yticklabels=["Empirical", "Disk-rich", "Halo-rich"],
        xticks=[40, 45, 50, 55],
    )
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.axvline(50, ls="--", lw=0.65, color="grey")
    for j, name in enumerate(["specdis", "spdist"]):
        for i, sc in enumerate(["empirical", "disk_rich", "halo_rich"]):
            r = t[
                (t.reference == name)
                & (t.scenario == sc)
                & (t.response == "assigned_5_10_from_reference_5_10")
            ].iloc[0]
            err(
                ax,
                100 * r.estimate,
                2 - i,
                100 * r.lo,
                100 * r.hi,
                [blue, red][j],
                ["o", "s"][j],
            )
        ax.plot(
            [],
            [],
            ["o", "s"][j],
            ms=4,
            c=[blue, red][j],
            label=["SpecDis", "SPDist"][j],
        )
    ax.legend(
        loc="center left",
        bbox_to_anchor=(0.98, 0.5),
        handletextpad=0.1,
        fontsize=8,
        frameon=False,
    )
    ax.set_xlabel(
        "Fraction originating at 5–10 kpc among assignments to 5–10 kpc (%)", labelpad=2
    )
    save(f, "Fig06")


def sky():
    import healpy as hp
    from astropy.coordinates import SkyCoord
    import astropy.units as u

    z = np.load(M / "FigA1_sky_footprint.npz")
    counts = z["counts"]
    area = z["area"]
    ok = area > 0
    assert abs(area.sum() - 23720.2016) < 1e-5 and counts[0].sum() == 293399980
    v = pd.read_csv(M / "distance_layers.csv").integrated_pdf_mass
    np.testing.assert_allclose(
        counts.sum(1)[1:], [sum(v[:3]), v[3], v[4]], atol=1e-4, rtol=0
    )
    rotate = hp.Rotator(coord=("G", "C"))

    def index(l, b):
        a, d = rotate(np.ravel(l), np.ravel(b), lonlat=True)
        return hp.ang2pix(64, a, d, lonlat=True, nest=True).reshape(l.shape)

    gal = SkyCoord(
        l=[0, 90, 180, 270, 30] * u.deg, b=[0, 0, 0, 0, 80] * u.deg, frame="galactic"
    )
    np.testing.assert_array_equal(
        index(gal.l.deg, gal.b.deg),
        hp.ang2pix(64, gal.icrs.ra.deg, gal.icrs.dec.deg, lonlat=True, nest=True),
    )
    mid = lambda a: (a[:-1] + a[1:]) / 2
    np.testing.assert_array_equal(
        z["pixel"], index(*np.meshgrid(mid(z["lon"]), mid(z["lat"])))
    )
    den = np.divide(
        counts, area, out=np.full_like(counts, np.nan, dtype=float), where=ok
    )
    limits = []
    for a in (den[0], den[1:]):
        lo, hi = np.percentile(a[np.isfinite(a) & (a > 0)], [1, 99])
        limits.append((float(f"{lo:.2g}"), float(f"{hi:.2g}")))
    # Exact inverse Mollweide at every image pixel. Longitude increases to the left.
    y, x = np.mgrid[1 - 1 / 600 : -1 : -1 / 600, -2 + 1 / 600 : 2 : 1 / 600]
    theta = np.arcsin(y)
    b = np.arcsin((2 * theta + np.sin(2 * theta)) / np.pi)
    lon = -np.pi * x / (2 * np.cos(theta))
    valid = np.abs(lon) <= np.pi
    pix = index(np.rad2deg(lon[valid]), np.rad2deg(b[valid]))
    assert lon[300, 1000] > 0 and lon[300, 1400] < 0
    f = plt.figure(figsize=(7, 4.83))
    meta = []
    for j, title in enumerate(["All PSF sources", r"$d<2$ kpc", "2–5 kpc", "5–10 kpc"]):
        ax = f.add_axes(
            [0.047 + 0.495 * (j % 2), 0.585 - 0.40 * (j // 2), 0.444, 0.338]
        )
        ax.set_axis_off()
        low, high = limits[int(j > 0)]
        cmap = mpl.colormaps["viridis"].copy()
        norm = colors.LogNorm(low, high, clip=True)
        a = np.full(x.shape, np.nan)
        a[valid] = den[j, pix]
        a[a == 0] = low
        im = ax.imshow(
            a, extent=[-2, 2, -1, 1], norm=norm, cmap=cmap, interpolation="none"
        )
        for l in np.arange(-120, 121, 60):
            t = np.linspace(-np.pi / 2, np.pi / 2, 300)
            ax.plot(-l / 90 * np.cos(t), np.sin(t), color="0.50", alpha=0.46, lw=0.35)
            ax.text(
                -l / 90, -1.065, str(l % 360) + "°", ha="center", va="top", fontsize=8
            )
        for lat in range(-60, 61, 30):
            from scipy.optimize import brentq

            t = brentq(
                lambda q: (2 * q + np.sin(2 * q)) / np.pi - np.sin(np.deg2rad(lat)),
                -np.pi / 2,
                np.pi / 2,
            )
            ax.plot(
                [-2 * np.cos(t), 2 * np.cos(t)],
                [np.sin(t)] * 2,
                color="0.50",
                lw=0.35,
                alpha=0.46,
            )
            if lat in (-60, 0, 60):
                ax.text(
                    -2 * np.cos(t) - (0.15 if lat else 0.045),
                    np.sin(t),
                    str(lat) + "°",
                    ha="right",
                    va="center",
                    fontsize=8,
                )
        ax.add_patch(Ellipse((0, 0), 4, 2, fill=False, lw=0.5, ec=ink))
        ax.set(xlim=(-2, 2), ylim=(-1, 1))
        ax.text(
            0.50,
            1.037,
            "(" + chr(97 + j) + ")  " + title,
            ha="center",
            transform=ax.transAxes,
            size=10,
        )
        meta.append(
            dict(
                panel=title,
                area=area.sum(),
                total=counts[j].sum(),
                outside=counts[j, ~ok].sum(),
                low=low,
                high=high,
                below=(den[j] < low).sum(),
                above=(den[j] > high).sum(),
                zero=(den[j] == 0).sum(),
            )
        )
        if j in [0, 3]:
            ticks = (
                [5000, 10000, 20000, 50000, 100000]
                if not j
                else [500, 1000, 2000, 5000, 10000, 20000]
            )
            cb = f.colorbar(
                im,
                cax=f.add_axes([0.073 if not j else 0.562, 0.091, 0.395, 0.023]),
                orientation="horizontal",
                extend="both",
                ticks=[i for i in ticks if low <= i <= high],
                format=ticker.FuncFormatter(lambda x, _: f"{x:,.0f}"),
            )
            cb.ax.minorticks_off()
            cb.ax.tick_params(length=2, pad=2)
            cb.set_label(
                [
                    r"(a)  PSF sources per deg$^2$",
                    r"(b–d)  Integrated probability per deg$^2$",
                ][int(j > 0)],
                labelpad=2,
            )
    pd.DataFrame(meta).to_csv(O / "sky.csv", index=False)
    save(f, "FigA1")


if __name__ == "__main__":
    f4()
    f5()
    f6()
    sky()
