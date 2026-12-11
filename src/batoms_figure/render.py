"""Render one structure panel with Blender + Batoms.

Usage:
    blender -b -P src/batoms_figure/render.py -- examples/bcc-Fe/figure.json

Writes out/panels/<name>.png (white background) and <name>.json holding the
orthographic projection, so the annotation step can place labels on the exact
atom positions.
"""

import itertools
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))

import addon_utils
import bpy
import numpy as np
from bpy_extras.object_utils import world_to_camera_view
from mathutils import Vector

from batoms_figure import config as config_module
from batoms_figure import project as pj
from batoms_figure import structure

ATOM_RGB = (0.42, 0.45, 0.57, 1.0)


def view_canvas(points, center, view, padding):
    """Camera box (width, height, depth) around the points, in Batoms' frame."""
    forward = np.asarray(view, dtype=float)
    forward = forward / np.linalg.norm(forward)
    right = np.cross([0.0, 0.0, 1.0], forward) + np.array([1e-6, 0.0, 0.0])
    right = right / np.linalg.norm(right)
    up = np.cross(forward, right) + np.array([0.0, 1e-6, 0.0])
    frame = np.array([right, up, forward])
    half = np.abs((points - center) @ frame.T).max(axis=0) + padding
    return [float(2 * half[0]), float(2 * half[1]), float(2 * half[2])]


def to_pixel(scene, point, size):
    """Pixel coordinates (origin top left) of a world point."""
    co = world_to_camera_view(scene, scene.camera, Vector(point))
    return [co.x * size[0], (1.0 - co.y) * size[1]]


def flat_material(name, rgba):
    """Emission material whose colour does not depend on the lighting."""
    material = bpy.data.materials.new(name)
    material.use_nodes = True
    nodes = material.node_tree.nodes
    links = material.node_tree.links
    nodes.clear()
    output = nodes.new("ShaderNodeOutputMaterial")
    emission = nodes.new("ShaderNodeEmission")
    emission.inputs["Color"].default_value = rgba
    emission.inputs["Strength"].default_value = 1.0
    links.new(emission.outputs["Emission"], output.inputs["Surface"])
    return material


def draw_cell_frame(cell, color, radius=0.035):
    """Twelve cylinders along the cell edges; Batoms' own cell is viewport only."""
    material = flat_material("cell_edge", color)
    corners = {
        (i, j, k): np.array([i, j, k], dtype=float) @ cell
        for i in (0, 1)
        for j in (0, 1)
        for k in (0, 1)
    }
    for (i, j, k), start in corners.items():
        for axis in range(3):
            index = [i, j, k]
            if index[axis] == 1:
                continue
            end_index = index.copy()
            end_index[axis] = 1
            vector = Vector(corners[tuple(end_index)]) - Vector(start)
            bpy.ops.mesh.primitive_cylinder_add(
                vertices=16,
                radius=radius,
                depth=vector.length,
                location=(Vector(start) + Vector(corners[tuple(end_index)])) / 2,
            )
            cylinder = bpy.context.object
            cylinder.name = "cell_edge_%d%d%d_%d" % (i, j, k, axis)
            cylinder.rotation_mode = "QUATERNION"
            cylinder.rotation_quaternion = vector.to_track_quat("Z", "Y")
            cylinder.data.materials.clear()
            cylinder.data.materials.append(material)


def set_up_batoms(name, atoms, cell, colors, scale):
    """Batoms model with one species per tag and no intra-atomic detail."""
    bpy.ops.wm.read_factory_settings(use_empty=True)
    addon_utils.enable("bl_ext.user_default.batoms", default_set=True)
    import bl_ext.user_default.batoms as batoms

    positions = np.array([pj.to_cartesian(cell, frac) for _, frac in atoms])
    model = batoms.Batoms(
        name,
        species=[tag for tag, _ in atoms],
        positions=positions,
        cell=np.array(cell),
        model_style=1,
    )
    model.scale = scale
    for tag, color in colors.items():
        model.species[tag].color = (*color, 1.0)
    return model


def add_bonds(model, tags, color, bond_max):
    """Batoms bond windows; a zero window draws nothing."""
    for pair in itertools.combinations_with_replacement(sorted(tags), 2):
        model.bond.settings.add(pair, {})
    for bond in model.bond.settings:
        bond.min, bond.max, bond.width, bond.style = 0.0, bond_max or 0.1, 0.07, "0"
        bond.color1 = bond.color2 = color


def main(argv):
    path = argv[argv.index("--") + 1] if "--" in argv else argv[-1]
    cfg = config_module.load(path)

    cell, atoms = structure.read_structure(cfg.structure)
    atoms = structure.replicate(atoms, cfg.replicate)
    if cfg.sites:
        atoms = structure.assign_sites(atoms, cfg.sites)

    palette = {site.code: site.color for site in cfg.sites}
    palette.update(cfg.colors)
    tags = sorted({tag for tag, _ in atoms})
    colors = {tag: palette.get(tag, config_module.DEFAULT_COLOR) for tag in tags}
    print("%s: %d atoms, species %s" % (cfg.name, len(atoms), tags))

    model = set_up_batoms(cfg.name, atoms, cell, colors, cfg.scale)
    add_bonds(model, tags, (*cfg.cell_color, 1.0), cfg.bond_max)
    model.draw()

    batoms_cell = bpy.data.objects.get("%s_cell" % cfg.name)
    if batoms_cell is not None:
        batoms_cell.hide_render = True
    draw_cell_frame(np.array(cell), (*cfg.cell_color, 1.0))

    model.render.engine = "cycles"
    model.render.samples = cfg.samples
    model.render.resolution = [cfg.pixels, cfg.pixels]
    model.render.transparent = True
    model.render.viewport = cfg.view
    model.render.lights.add("key", type="SUN", energy=4.0, direction=[0.8, 0.4, -1.0])
    model.render.lights.add(
        "fill", type="SUN", energy=1.2, direction=[-0.7, -0.6, -0.3]
    )

    scene = bpy.context.scene
    scene.view_settings.view_transform = "Standard"
    world = bpy.data.worlds.new("W")
    scene.world = world
    world.use_nodes = True
    background = world.node_tree.nodes["Background"]
    background.inputs[0].default_value = (1, 1, 1, 1)
    background.inputs[1].default_value = 0.6

    centre = 0.5 * np.array(cell).sum(axis=0)
    corners = np.array(list(itertools.product((0.0, 1.0), repeat=3))) @ np.array(cell)
    canvas = view_canvas(
        np.vstack([corners, np.array([pj.to_cartesian(cell, f) for _, f in atoms])]),
        centre,
        cfg.view,
        1.3,
    )

    panel_dir = cfg.out_dir / "panels"
    panel_dir.mkdir(parents=True, exist_ok=True)
    out_png = panel_dir / (cfg.name + ".png")
    model.get_image(output=str(out_png), center=centre, canvas=canvas)

    size = [scene.render.resolution_x, scene.render.resolution_y]
    probes = [
        centre.tolist(),
        (centre + [1.0, 0.0, 0.0]).tolist(),
        (centre + [0.0, 1.0, 0.0]).tolist(),
        (centre + [0.0, 0.0, 1.0]).tolist(),
    ]
    pixels = [to_pixel(scene, point, size) for point in probes]
    coef = pj.fit_affine(probes, pixels)
    error = pj.residual(coef, probes, pixels)
    if error > 0.05:
        raise SystemExit("projection off by %.3f px" % error)

    radius = min(model.species[tag].radius for tag in tags) * cfg.scale
    payload = {
        "panel": cfg.name,
        "image": cfg.name + ".png",
        "size": size,
        "cell": [list(row) for row in cell],
        "coef": coef,
        "radius_A": float(radius),
        "colors": {tag: list(colors[tag]) for tag in tags},
        "atoms": [
            {
                "tag": tag,
                "frac": list(frac),
                "px": to_pixel(scene, pj.to_cartesian(cell, frac), size),
            }
            for tag, frac in atoms
        ],
    }
    (panel_dir / (cfg.name + ".json")).write_text(json.dumps(payload, indent=1))

    from PIL import Image

    image = Image.open(out_png).convert("RGBA")
    white = Image.new("RGBA", image.size, (255, 255, 255, 255))
    white.alpha_composite(image)
    white.convert("RGB").save(out_png)
    print(
        "WROTE %s  (%dx%d, fit residual %.1e px)" % (out_png, size[0], size[1], error)
    )


if __name__ == "__main__":
    main(sys.argv)
