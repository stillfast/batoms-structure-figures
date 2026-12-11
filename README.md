# batoms-structure-figures

[![tests](https://github.com/stillfast/batoms-structure-figures/actions/workflows/tests.yml/badge.svg)](https://github.com/stillfast/batoms-structure-figures/actions/workflows/tests.yml)

A small, reusable example of a **two-stage** pipeline for publication-quality
crystal structure figures:

1. **Render** the spheres and the cell frame with Blender + Batoms (Cycles),
   and export the orthographic camera projection as JSON.
2. **Annotate** the render with matplotlib: axis letters, site numerals, arrows
   and a legend. The spheres stay a raster render, every label stays vector in
   the PDF/SVG.

The projection export is the point of the design. Because an orthographic camera
maps world coordinates to pixels affinely, the annotation step can put a label
on the *centre of a specific atom* instead of eyeballing an offset — and text
changes do not require a re-render.

```
structure file ──► render.py (Blender + Batoms) ──► out/panels/<name>.png
                                                    out/panels/<name>.json
                                                            │  (projection)
                                                            ▼
                          annotate.py (matplotlib) ──► out/<name>.png/.pdf/.svg
```

## Requirements

| Item | Version used | Notes |
| --- | --- | --- |
| Blender | 4.5 LTS | Cycles renderer, bundled Python 3.11 |
| Batoms | 2.3 | `batoms` extension, see below |
| Python packages | numpy, matplotlib, ase, pillow | all shipped with Batoms |

Install Batoms into Blender:

```bash
git clone https://github.com/beautiful-atoms/beautiful-atoms
cd beautiful-atoms
blender --command extension build
blender --command extension install-file -r user_default dist/*.zip
```

Everything runs inside Blender's Python, so no virtual environment is needed.
`tests/` uses the standard library only and runs on any Python 3.9+.

## Quick start

```bash
# 1. render (Blender)
blender -b -P src/batoms_figure/render.py -- examples/bcc-Fe/figure.json

# 2. annotate (matplotlib, Blender's bundled Python)
PYTHONPATH="$HOME/Library/Application Support/Blender/4.5/extensions/.local/lib/python3.11/site-packages" \
  ~/Applications/Blender.app/Contents/Resources/4.5/python/bin/python3.11 \
  src/batoms_figure/annotate.py examples/bcc-Fe/figure.json
```

Output goes to `examples/<name>/out/`: `bcc-Fe.png` (600 dpi), `bcc-Fe.pdf`,
`bcc-Fe.svg`, plus the intermediate `out/panels/`.

Run the tests with `python3 -m unittest discover -s tests`.

## Examples

| alpha-U | beta-U with five sites |
| --- | --- |
| ![alpha-U](docs/alpha-U.png) | ![beta-U](docs/beta-U-sites.png) |

| Example | Shows |
| --- | --- |
| `examples/bcc-Fe` | smallest case: one species, face images on, legend, axis letters |
| `examples/alpha-U` | an arrow between two fractional positions, labelled `y` |
| `examples/beta-U-sites` | five Wyckoff sites, one colour each, roman numerals, site legend |

Renders take about 6 s (Fe), 40 s (alpha-U) and 45 s (beta-U) on an M-series
laptop at the settings in the example files.

## Configuration

One JSON file per figure. `figure.structure` is resolved relative to the file,
`out_dir` defaults to `out/`.

```json
{
  "figure": {"name": "alpha-U", "structure": "POSCAR", "size_cm": [9.8, 7.2]},
  "render": {"view": [1.0, 0.35, 0.25], "scale": 0.22, "samples": 128,
             "replicate": [false, true, true],
             "colors": {"U": [0.42, 0.45, 0.57]}},
  "annotate": {
    "legend": ["U (4c)"],
    "arrow": {"start": [0.0, 1.0, 0.75], "end": [0.0, 0.900867, 0.75], "text": "y"}
  }
}
```

| Key | Default | Meaning |
| --- | --- | --- |
| `figure.name` | required | output stem and Batoms object name |
| `figure.structure` | required | any file `ase.io.read` understands (CIF, POSCAR, XYZ, …) |
| `figure.size_cm` | `[9.8, 7.2]` | figure size in centimetres |
| `figure.out_dir` | `out` | output directory, relative to the config |
| `render.view` | `[1.0, 0.6, 0.35]` | orthographic camera direction |
| `render.scale` | `0.25` | sphere radius = van der Waals radius × scale |
| `render.samples` | `192` | Cycles samples |
| `render.pixels` | `2000` | render size in pixels |
| `render.bond_max` | `0.0` | bond length window in Å; `0` draws no bonds |
| `render.replicate` | `[true, true, true]` | add periodic images on the cell faces per axis |
| `render.colors` | `{}` | element (or species) → RGB in 0–1 |
| `render.cell_color` | `[0.60, 0.79, 0.54]` | colour of the cell frame and bonds |
| `annotate.axis_letters` | `true` | write `a`, `b`, `c` at the far end of each cell vector |
| `annotate.legend` | `[]` | legend labels for the single-species case |
| `annotate.labels` | `[]` | `{frac, text}` labels at fractional positions |
| `annotate.arrow` | – | `{start, end, text}` between fractional positions |
| `annotate.site_numerals` | `true` | roman numerals on one representative atom per site |
| `sites` | `[]` | `{code, name, wyckoff, color, atoms}` site orbits |

### Site colouring

`sites` tags every atom with the site whose orbit contains it (periodic
distance < 1e-4). The Batoms species name is the site `code`, so it must follow
Batoms' convention `<element>_<label>` — Batoms looks the element up as
`code.split("_")[0]`. `name` is only what the legend prints.

The `atoms` orbit does not have to lie inside the unit cell; positions are
compared modulo 1.

## Layout rules

- **Axis letters** take the end of their own cell vector that is furthest from
  the atom cloud, step outwards by one sphere radius plus 70 px, and are
  clamped to the canvas.
- **Site numerals** go on the atom of that site nearest to the camera that is
  not covered by a nearer sphere; numerals use a dark halo so they read on any
  colour.
- **Legend** is drawn on a separate full-figure axes in centimetres, so the row
  spacing does not depend on the panel aspect ratio.

## Provenance

The pipeline is extracted from the figures of a uranium pseudopotential paper;
see `AGENTS.md` for the exact source, what was generalised and what was left
behind. Licence: MIT.
