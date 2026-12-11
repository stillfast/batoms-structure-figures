"""Projection and layout arithmetic; standard library only.

The renderer exports an orthographic projection as two rows of four numbers,
``pixel = coef @ [x, y, z, 1]``.  Everything the annotation step needs to place
letters, numerals and arrows is derived from that matrix here, so it can be
tested without Blender.
"""

import math

AXIS_NAMES = (("a", 0), ("b", 1), ("c", 2))


def solve(matrix, rhs):
    """Gaussian elimination with partial pivoting."""
    size = len(matrix)
    work = [list(row) + [rhs[i]] for i, row in enumerate(matrix)]
    for col in range(size):
        pivot = max(range(col, size), key=lambda row: abs(work[row][col]))
        if abs(work[pivot][col]) < 1e-12:
            raise ValueError("singular system")
        work[col], work[pivot] = work[pivot], work[col]
        for row in range(col + 1, size):
            factor = work[row][col] / work[col][col]
            for k in range(col, size + 1):
                work[row][k] -= factor * work[col][k]
    out = [0.0] * size
    for row in range(size - 1, -1, -1):
        total = work[row][size] - sum(
            work[row][k] * out[k] for k in range(row + 1, size)
        )
        out[row] = total / work[row][row]
    return out


def fit_affine(probes, pixels):
    """Affine world -> pixel map from four probe points, as 2x4 coefficients."""
    design = [[*probe, 1.0] for probe in probes]
    if len(design) != 4:
        raise ValueError("fit_affine needs exactly four probe points")
    return [solve(design, [point[axis] for point in pixels]) for axis in range(2)]


def project(coef, point):
    """Pixel coordinates of a world point."""
    return tuple(
        coef[axis][0] * point[0]
        + coef[axis][1] * point[1]
        + coef[axis][2] * point[2]
        + coef[axis][3]
        for axis in range(2)
    )


def residual(coef, probes, pixels):
    """Largest pixel error of the fitted map on the probe points."""
    return max(
        abs(actual - expected)
        for probe, point in zip(probes, pixels)
        for actual, expected in zip(project(coef, probe), point)
    )


def camera_axis(coef):
    """World direction pointing towards the camera, from the two screen rows."""
    right, up = coef[0][:3], coef[1][:3]
    normal = (
        right[1] * (-up[2]) - right[2] * (-up[1]),
        right[2] * (-up[0]) - right[0] * (-up[2]),
        right[0] * (-up[1]) - right[1] * (-up[0]),
    )
    length = math.sqrt(sum(value * value for value in normal)) or 1.0
    return tuple(value / length for value in normal)


def to_cartesian(cell, frac):
    """Cartesian position of a fractional position."""
    return tuple(sum(frac[k] * cell[k][m] for k in range(3)) for m in range(3))


def depths(cell, coef, atoms):
    """Signed distance of every atom along the camera axis; larger is nearer."""
    axis = camera_axis(coef)
    out = []
    for _, frac in atoms:
        world = to_cartesian(cell, frac)
        out.append(sum(world[m] * axis[m] for m in range(3)))
    return out


def axis_letters(cell, coef, centres, radius_px, size, margin):
    """Pixel position of a, b, c at the far end of their own cell vectors.

    Each letter takes the end of its axis that lies furthest from the atom
    cloud and steps outwards by one sphere radius plus a margin, clamped to the
    canvas.
    """
    mid = (
        sum(p[0] for p in centres) / len(centres),
        sum(p[1] for p in centres) / len(centres),
    )
    out = {}
    for name, axis in AXIS_NAMES:
        ends = []
        for value in (0.0, 1.0):
            frac = [0.0, 0.0, 0.0]
            frac[axis] = value
            ends.append(project(coef, to_cartesian(cell, frac)))
        corner = max(ends, key=lambda p: (p[0] - mid[0]) ** 2 + (p[1] - mid[1]) ** 2)
        dx, dy = corner[0] - mid[0], corner[1] - mid[1]
        length = math.hypot(dx, dy) or 1.0
        point = (
            corner[0] + dx / length * (radius_px + margin),
            corner[1] + dy / length * (radius_px + margin),
        )
        out[name] = (
            min(max(point[0], 26.0), size[0] - 26.0),
            min(max(point[1], 26.0), size[1] - 26.0),
        )
    return out


def visible_representatives(tags, depth, centres, radius_px, clearance=1.35):
    """One atom per tag whose centre is not covered by a nearer sphere."""
    order = sorted(range(len(tags)), key=lambda index: -depth[index])
    picked = {}
    for index in order:
        tag = tags[index]
        if tag in picked:
            continue
        covered = any(
            depth[other] > depth[index]
            and math.hypot(
                centres[other][0] - centres[index][0],
                centres[other][1] - centres[index][1],
            )
            < clearance * radius_px
            for other in range(len(tags))
            if other != index
        )
        if not covered:
            picked[tag] = index
    return picked
