"""Configuration files: defaults, required fields and clear errors."""

import json
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from batoms_figure import config


def write(tmp, payload, structure=True):
    root = Path(tmp)
    if structure:
        (root / "POSCAR").write_text("dummy\n")
    path = root / "figure.json"
    path.write_text(json.dumps(payload))
    return path


BASE = {"figure": {"name": "demo", "structure": "POSCAR"}}


class LoadTest(unittest.TestCase):
    def test_defaults(self):
        with tempfile.TemporaryDirectory() as tmp:
            cfg = config.load(write(tmp, BASE))
            self.assertEqual(cfg.name, "demo")
            self.assertEqual(cfg.size_cm, (9.8, 7.2))
            self.assertEqual(cfg.replicate, (True, True, True))
            self.assertEqual(cfg.samples, 192)
            self.assertEqual(cfg.out_dir, Path(tmp).resolve() / "out")
            self.assertEqual(cfg.axis_letters, True)
            self.assertEqual(cfg.sites, ())

    def test_relative_structure_is_resolved(self):
        with tempfile.TemporaryDirectory() as tmp:
            cfg = config.load(write(tmp, BASE))
            self.assertEqual(cfg.structure, Path(tmp).resolve() / "POSCAR")

    def test_sites_and_arrow(self):
        payload = dict(BASE)
        payload["sites"] = [
            {
                "code": "U1",
                "name": "U-I",
                "wyckoff": "2a",
                "color": [0.3, 0.4, 0.7],
                "atoms": [[0, 0, 0]],
            }
        ]
        payload["annotate"] = {
            "legend": ["U (4c)"],
            "labels": [{"frac": [0, 0.1, 0.25], "text": "y"}],
            "arrow": {"start": [0, 1, 0.25], "end": [0, 0.9, 0.25], "text": "y"},
        }
        with tempfile.TemporaryDirectory() as tmp:
            cfg = config.load(write(tmp, payload))
            self.assertEqual(cfg.sites[0].code, "U1")
            self.assertEqual(cfg.sites[0].atoms, ((0.0, 0.0, 0.0),))
            self.assertEqual(cfg.arrow.start, (0.0, 1.0, 0.25))
            self.assertEqual(cfg.labels[0].text, "y")

    def test_missing_name(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(ValueError):
                config.load(write(tmp, {"figure": {"structure": "POSCAR"}}))

    def test_missing_structure_file(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(FileNotFoundError):
                config.load(write(tmp, BASE, structure=False))

    def test_bad_vector_length(self):
        payload = {"figure": {"name": "demo", "structure": "POSCAR", "size_cm": [9.8]}}
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(ValueError):
                config.load(write(tmp, payload))


if __name__ == "__main__":
    unittest.main()
