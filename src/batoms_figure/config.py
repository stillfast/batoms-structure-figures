"""Per-figure configuration loaded from a JSON file.

JSON is used instead of TOML so the loader stays on the standard library of
every Python 3 release, and so the tests run without Blender.
"""

import json
from dataclasses import dataclass
from pathlib import Path

DEFAULT_COLOR = (0.42, 0.45, 0.57)
DEFAULT_CELL_COLOR = (0.60, 0.79, 0.54)


@dataclass(frozen=True)
class Site:
    """One crystallographic site: Batoms species code, label, orbit positions."""

    code: str
    name: str
    wyckoff: str
    color: tuple
    atoms: tuple


@dataclass(frozen=True)
class Label:
    frac: tuple
    text: str


@dataclass(frozen=True)
class Arrow:
    start: tuple
    end: tuple
    text: str


@dataclass(frozen=True)
class Config:
    name: str
    structure: Path
    size_cm: tuple
    out_dir: Path
    view: tuple
    scale: float
    samples: int
    pixels: int
    bond_max: float
    replicate: tuple
    colors: dict
    cell_color: tuple
    axis_letters: bool
    legend: tuple
    labels: tuple
    arrow: object
    site_numerals: bool
    sites: tuple


def _vector(values, length, field):
    out = tuple(float(v) for v in values)
    if len(out) != length:
        raise ValueError("%s: expected %d numbers, got %d" % (field, length, len(out)))
    return out


def load(path):
    """Read one figure configuration, filling in documented defaults."""
    path = Path(path).resolve()
    data = json.loads(path.read_text())
    fig = data.get("figure", {})
    render = data.get("render", {})
    annotate = data.get("annotate", {})

    if "name" not in fig:
        raise ValueError("%s: figure.name is required" % path)
    if "structure" not in fig:
        raise ValueError("%s: figure.structure is required" % path)
    structure = (path.parent / fig["structure"]).resolve()
    if not structure.is_file():
        raise FileNotFoundError(structure)

    sites = tuple(
        Site(
            code=site["code"],
            name=site.get("name", site["code"]),
            wyckoff=site.get("wyckoff", ""),
            color=_vector(site["color"], 3, "sites.color"),
            atoms=tuple(_vector(pos, 3, "sites.atoms") for pos in site["atoms"]),
        )
        for site in data.get("sites", [])
    )

    labels = tuple(
        Label(frac=_vector(item["frac"], 3, "labels.frac"), text=item["text"])
        for item in annotate.get("labels", [])
    )

    arrow = annotate.get("arrow")
    if arrow is not None:
        arrow = Arrow(
            start=_vector(arrow["start"], 3, "arrow.start"),
            end=_vector(arrow["end"], 3, "arrow.end"),
            text=arrow.get("text", ""),
        )

    return Config(
        name=fig["name"],
        structure=structure,
        size_cm=_vector(fig.get("size_cm", (9.8, 7.2)), 2, "figure.size_cm"),
        out_dir=(path.parent / fig.get("out_dir", "out")).resolve(),
        view=_vector(render.get("view", (1.0, 0.6, 0.35)), 3, "render.view"),
        scale=float(render.get("scale", 0.25)),
        samples=int(render.get("samples", 192)),
        pixels=int(render.get("pixels", 2000)),
        bond_max=float(render.get("bond_max", 0.0)),
        replicate=tuple(
            bool(flag) for flag in render.get("replicate", (True, True, True))
        ),
        colors={
            key: _vector(value, 3, "render.colors")
            for key, value in render.get("colors", {}).items()
        },
        cell_color=_vector(
            render.get("cell_color", DEFAULT_CELL_COLOR), 3, "render.cell_color"
        ),
        axis_letters=bool(annotate.get("axis_letters", True)),
        legend=tuple(annotate.get("legend", ())),
        labels=labels,
        arrow=arrow,
        site_numerals=bool(annotate.get("site_numerals", True)),
        sites=sites,
    )
