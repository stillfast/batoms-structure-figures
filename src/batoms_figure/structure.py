"""Structure reading, face replication and site tagging.

Standard library only; ASE is imported inside read_structure so the tests and
the layout code never need it.
"""

import itertools

EPS = 1e-6


def read_structure(path):
    """Return (cell rows, [(symbol, fractional position)]) for a structure file."""
    from ase.io import read

    atoms = read(str(path))
    cell = tuple(tuple(float(value) for value in row) for row in atoms.cell)
    scaled = zip(atoms.get_chemical_symbols(), atoms.get_scaled_positions(wrap=True))
    return cell, [(symbol, tuple(float(v) for v in frac)) for symbol, frac in scaled]


def replicate(atoms, axes):
    """Add the periodic images that sit on the cell faces.

    axes flags which lattice directions may be translated.  Only images inside
    the cell are kept, so an atom on a face is drawn on both sides of it.
    """
    ranges = [(-1, 0, 1) if axis else (0,) for axis in axes]
    out, seen = [], set()
    for tag, frac in atoms:
        for shift in itertools.product(*ranges):
            moved = [frac[i] + shift[i] for i in range(3)]
            if not all(-EPS <= value <= 1 + EPS for value in moved):
                continue
            clamped = tuple(min(max(value, 0.0), 1.0) for value in moved)
            key = (tag,) + tuple(round(value, 6) for value in clamped)
            if key in seen:
                continue
            seen.add(key)
            out.append((tag, clamped))
    return out


def periodic_distance(a, b):
    """Largest per-axis separation of two fractional positions, modulo 1."""
    return max(min(abs(x - y) % 1.0, 1.0 - abs(x - y) % 1.0) for x, y in zip(a, b))


def assign_sites(atoms, sites):
    """Tag every atom with the code of the site whose orbit contains it."""
    out = []
    for tag, frac in atoms:
        for site in sites:
            if any(periodic_distance(frac, pos) < 1e-4 for pos in site.atoms):
                tag = site.code
                break
        out.append((tag, frac))
    return out
