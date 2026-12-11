"""Compose the annotations over a rendered panel.

Usage:
    python3 src/batoms_figure/annotate.py examples/bcc-Fe/figure.json

Reads out/panels/<name>.{png,json} and writes <name>.png, .pdf and .svg: the
shaded spheres stay a raster render, every letter, numeral and arrow is vector.
"""

import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))

import matplotlib

matplotlib.use("Agg")
import matplotlib.patheffects as pe  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import FancyArrowPatch, Rectangle  # noqa: E402

from batoms_figure import config as config_module  # noqa: E402
from batoms_figure import project as pj  # noqa: E402

CM = 1 / 2.54
INK = (0.13, 0.13, 0.13)
GUIDE = (0.71, 0.33, 0.10)

plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 8,
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial",
        "mathtext.it": "Arial:italic",
        "mathtext.bf": "Arial:bold",
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
    }
)


def text(ax, point, string, color=INK, offset=(0, 0), ha="center", va="center", size=8):
    """Text anchored at a pixel position, offset in points, with a white halo."""
    artist = ax.annotate(
        string,
        xy=point,
        xytext=offset,
        textcoords="offset points",
        ha=ha,
        va=va,
        fontsize=size,
        color=color,
        zorder=7,
    )
    artist.set_path_effects([pe.withStroke(linewidth=2.5, foreground="white")])
    return artist


def legend_items(cfg, meta):
    """(colour, label) rows for the left-hand legend."""
    if cfg.sites:
        return [
            (site.color, site.name + (" (%s)" % site.wyckoff if site.wyckoff else ""))
            for site in cfg.sites
        ]
    color = next(iter(meta["colors"].values()), config_module.DEFAULT_COLOR)
    return [(color, label) for label in cfg.legend]


def draw_legend(fig, items, x_cm, y_cm, size_cm, step_cm=0.45):
    """Colour swatches with their labels, laid out in centimetres."""
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, size_cm[0])
    ax.set_ylim(0, size_cm[1])
    ax.set_axis_off()
    ax.patch.set_visible(False)
    for row, (color, label) in enumerate(items):
        y = y_cm - row * step_cm
        ax.add_patch(
            Rectangle((x_cm, y - 0.11), 0.22, 0.22, facecolor=color, edgecolor="none")
        )
        ax.text(x_cm + 0.36, y, label, fontsize=8, color=INK, va="center")


def main(path):
    cfg = config_module.load(path)
    panel_dir = cfg.out_dir / "panels"
    meta = json.loads((panel_dir / (cfg.name + ".json")).read_text())
    image = plt.imread(panel_dir / meta["image"])
    coef, cell = meta["coef"], meta["cell"]
    width_cm, height_cm = cfg.size_cm
    radius_px = (
        meta["radius_A"] * (coef[0][0] ** 2 + coef[0][1] ** 2 + coef[0][2] ** 2) ** 0.5
    )

    items = legend_items(cfg, meta)
    left_cm = 2.7 if items else 0.2
    ratio = meta["size"][1] / meta["size"][0]
    panel_w = min(width_cm - left_cm - 0.2, (height_cm - 0.4) / ratio)
    panel_h = panel_w * ratio

    fig = plt.figure(figsize=(width_cm * CM, height_cm * CM))
    ax = fig.add_axes(
        [
            left_cm / width_cm,
            (height_cm - 0.2 - panel_h) / height_cm,
            panel_w / width_cm,
            panel_h / height_cm,
        ]
    )
    ax.imshow(
        image, extent=(0, meta["size"][0], meta["size"][1], 0), interpolation="none"
    )
    ax.set_xlim(0, meta["size"][0])
    ax.set_ylim(meta["size"][1], 0)
    ax.set_axis_off()

    if cfg.axis_letters:
        centres = [tuple(atom["px"]) for atom in meta["atoms"]]
        for name, point in pj.axis_letters(
            cell, coef, centres, radius_px, meta["size"], 70.0
        ).items():
            text(ax, point, name, size=8.5).set_style("italic")

    if cfg.site_numerals and cfg.sites:
        tags = [atom["tag"] for atom in meta["atoms"]]
        centres = [tuple(atom["px"]) for atom in meta["atoms"]]
        depth = pj.depths(
            cell, coef, [(atom["tag"], tuple(atom["frac"])) for atom in meta["atoms"]]
        )
        picked = pj.visible_representatives(tags, depth, centres, radius_px)
        for site in cfg.sites:
            index = picked.get(site.code)
            if index is None:
                continue
            numeral = site.name.rsplit("-", 1)[-1]
            artist = ax.text(
                *centres[index],
                numeral,
                ha="center",
                va="center",
                fontsize=6.5,
                color="white",
                zorder=6
            )
            artist.set_path_effects(
                [pe.withStroke(linewidth=1.2, foreground=(0.15, 0.15, 0.15))]
            )

    for label in cfg.labels:
        point = pj.project(coef, pj.to_cartesian(cell, label.frac))
        text(ax, point, label.text, color=GUIDE, offset=(7, 0), ha="left")

    if cfg.arrow is not None:
        start = pj.project(coef, pj.to_cartesian(cell, cfg.arrow.start))
        end = pj.project(coef, pj.to_cartesian(cell, cfg.arrow.end))
        ax.add_patch(
            FancyArrowPatch(
                start,
                end,
                arrowstyle="-|>",
                mutation_scale=8,
                lw=0.9,
                color=GUIDE,
                shrinkA=0,
                shrinkB=0,
                zorder=6,
            )
        )
        if cfg.arrow.text:
            text(ax, start, cfg.arrow.text, color=GUIDE, offset=(7, 0), ha="left")

    if items:
        draw_legend(
            fig,
            items,
            0.35,
            0.2 + panel_h / 2 + 0.9 * (1 if len(items) > 1 else 0) + 0.4,
            cfg.size_cm,
        )

    cfg.out_dir.mkdir(parents=True, exist_ok=True)
    for suffix in (".png", ".pdf", ".svg"):
        out = cfg.out_dir / (cfg.name + suffix)
        fig.savefig(out, dpi=600)
        print("WROTE", out)
    plt.close(fig)


if __name__ == "__main__":
    main(sys.argv[1])
