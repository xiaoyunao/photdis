"""Figure 8 comparison proof, with full DES tails kept separately from fixed grids."""

from pathlib import Path
import hashlib, json, os, sys
import numpy as np

sys.path.insert(0, "scripts")
for file, expected in json.loads(Path("configs/v3_10_figure_style.json").read_text())[
    "files"
].items():
    assert hashlib.sha256(Path(file).read_bytes()).hexdigest() == expected
from v3_8_direct_figures import density, STYLE, ORANGE, plt, LogNorm

Y = Path("manifests/aj28")
bands = ["lt18", "18-20", "20-21", "21-22", "22-23"]


def extend():
    m = np.load(Path(os.environ["X"]) / "matched.npz")
    g = np.load(Y / "external_grids.npz")
    e = np.r_[g["log_d_edges"], 2.4 + 0.04 * np.arange(1, 6)]
    f = np.r_[np.arange(-14, -5, 0.25), g["delta_mu_edges"]]
    out = dict(log_d_edges=e, delta_mu_edges=f)
    for i, b in enumerate(bands):
        z = m["bin"] == i
        x = np.log10(m["ref"][z])
        for label, v, edges in [
            ("direct", np.log10(m["d"][z]), e),
            ("residual", 5 * np.log10(m["d"][z] / m["ref"][z]), f),
        ]:
            a = np.histogram2d(x, v, (e, edges))[0].astype("int32")
            assert a.sum() == z.sum()
            np.testing.assert_array_equal(
                g["des_" + b + "_" + label],
                a[:95, :95] if label == "direct" else a[:95, -40:],
            )
            out["des_" + b + "_" + label] = a
    np.savez_compressed(Y / "display.npz", **out)


def plate():
    old = np.load("manifests/aj27/external_grids.npz")
    des = np.load(Y / "display.npz")
    plt.rcParams.update(STYLE)
    fig = plt.figure(figsize=(14.2, 7.0))
    gs = fig.add_gridspec(
        2,
        3,
        left=0.085,
        right=0.91,
        top=0.89,
        bottom=0.16,
        wspace=0.23,
        hspace=0.04,
        height_ratios=[1, 0.49],
    )
    for j, (key, title, n, limits, low) in enumerate(
        [
            ("west_primary", "West et al.", 9119, (-1.4, 0.7), (-3.65, 2.6)),
            ("late_primary", "LaTE-MoVeRS", 949, (-1.4, 0), (-1, 2.6)),
            ("des", "DES Y6 RRab candidates", 696, (0.86, 2.6), (-14, 1.6)),
        ]
    ):
        g = des if j == 2 else old
        xe = g["log_d_edges"]
        top = fig.add_subplot(gs[0, j])
        bot = fig.add_subplot(gs[1, j], sharex=top)
        for ax, label, ye in [
            (top, "direct", xe),
            (bot, "residual", g["delta_mu_edges"]),
        ]:
            h = sum(g[key + "_" + b + "_" + label] for b in bands)
            assert h.sum() == n
            ii, jj = np.nonzero(h)
            cnt = h[ii, jj].astype(int)
            x, y = [
                np.repeat((e[idx] + e[idx + 1]) / 2, cnt)
                for e, idx in [(xe, ii), (ye, jj)]
            ]

            # Reuse the locked density renderer with one common scale and colorbar.
            class Shared:
                def colorbar(self, img, **kw):
                    img.set_norm(LogNorm(1, 200))

            np.testing.assert_array_equal(density(Shared(), ax, x, y, xe, ye), h)
            ax.set_xlim(limits)
            ylimits = (-0.96, 2.6) if j == 2 else limits
            ax.set_ylim(ylimits if ax is top else low)
            assert np.all(
                (x >= limits[0])
                & (x <= limits[1])
                & (y >= ax.get_ylim()[0])
                & (y <= ax.get_ylim()[1])
            )
            ax.tick_params(direction="in", top=True, right=True)
        top.tick_params(labelbottom=False)
        top.set_title(title, pad=10)
        top.plot(limits, limits, "--", lw=1.4, c=ORANGE)
        top.text(0.05, 0.91, f"$N = {n:,}$", transform=top.transAxes, fontsize=14)
        bot.axhline(0, lw=1.4, ls="--", color=ORANGE)
        top.set_xticks(
            [[-1, -0.5, 0, 0.5], [-1.2, -0.9, -0.6, -0.3, 0], [1, 1.5, 2, 2.5]][j]
        )
        top.set_yticks(
            [
                [-1, -0.5, 0, 0.5],
                [-1.2, -0.9, -0.6, -0.3, 0],
                [-0.5, 0, 0.5, 1, 1.5, 2, 2.5],
            ][j]
        )
        bot.set_yticks([[-3, -2, -1, 0, 1, 2], [0, 1, 2], [-12, -8, -4, 0]][j])
        if j == 0:
            top.set_ylabel(r"$\log_{10}(d_{\rm Photdis}/{\rm kpc})$")
            bot.set_ylabel(r"$\Delta\mu$ (mag)")
    fig.text(
        0.497,
        0.045,
        r"$\log_{10}(d_{\rm published}/{\rm kpc})$",
        ha="center",
        fontsize=17,
    )
    bar = fig.colorbar(
        top.collections[0],
        cax=fig.add_axes([0.93, 0.16, 0.012, 0.73]),
        ticks=[1, 3, 10, 30, 100, 200],
    )
    bar.set_ticklabels(["1", "3", "10", "30", "100", "200"])
    bar.set_label("Objects per bin")
    for ext in ["pdf", "png"]:
        fig.savefig("docs/aj28/Figure8_preview." + ext, dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    if "--extend" in sys.argv:
        extend()
    plate()
