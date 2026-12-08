#!/usr/bin/env python3
"""Unit tests for ``pythonscad._frame`` (Frame and FaceList).

The module is loaded by file path (not via ``import pythonscad._frame``) so
that the package ``__init__`` and the compiled ``_openscad`` extension are
not needed.
"""

import importlib.util
import os
import unittest

_HERE = os.path.dirname(os.path.abspath(__file__))
_FRAME_PY = os.path.join(_HERE, os.pardir, "libraries", "python", "pythonscad", "_frame.py")


def _load_frame():
    spec = importlib.util.spec_from_file_location("_pythonscad_frame_under_test", _FRAME_PY)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


fm = _load_frame()

Z = [0, 0, 1]


def frame(x, y, z, o):
    """Build a Frame from axis columns and origin."""
    return fm.Frame(
        [
            [x[0], y[0], z[0], o[0]],
            [x[1], y[1], z[1], o[1]],
            [x[2], y[2], z[2], o[2]],
            [0, 0, 0, 1],
        ]
    )


class FakeFace:
    """Stand-in for a faces() element: only supports face["matrix"]."""

    def __init__(self, name, mat):
        self.name = name
        self.mat = mat

    def __getitem__(self, key):
        return self.mat if key == "matrix" else None


def step_faces():
    # big block 0..10 high, small block on top up to 15, a roof slope at 20
    return fm.FaceList(
        [
            FakeFace("top_small", frame([1, 0, 0], [0, 1, 0], [0, 0, 1], [0, 0, 15])),
            FakeFace("top_big", frame([1, 0, 0], [0, 1, 0], [0, 0, 1], [0, 0, 10])),
            FakeFace("bottom", frame([1, 0, 0], [0, -1, 0], [0, 0, -1], [0, 0, 0])),
            FakeFace("side", frame([0, 1, 0], [0, 0, 1], [1, 0, 0], [5, 0, 5])),
            # plain list matrix, as returned without the C wrapper
            FakeFace("slope", [[1, 0, 0, 0], [0, 0.6, -0.8, 0], [0, 0.8, 0.6, 20], [0, 0, 0, 1]]),
        ]
    )


class FrameTests(unittest.TestCase):
    def test_is_list(self):
        f = fm.Frame()
        self.assertIsInstance(f, list)
        self.assertEqual(f, [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])

    def test_rejects_bad_shape(self):
        with self.assertRaises(ValueError):
            fm.Frame([[1, 0, 0], [0, 1, 0], [0, 0, 1]])

    def test_properties(self):
        f = frame([2, 0, 0], [0, 1, 0], [0, 0, 3], [1, 2, 3])
        self.assertEqual(f.origin, [1, 2, 3])
        self.assertEqual(f.x, [1, 0, 0])
        self.assertEqual(f.normal, [0, 0, 1])

    def test_is_facing(self):
        f = fm.Frame()
        self.assertTrue(f.is_facing([0, 0, 5]))
        self.assertFalse(f.is_facing([0, 1, 0]))
        self.assertFalse(f.is_facing([0, 0, -1]))

    def test_height(self):
        self.assertAlmostEqual(frame([1, 0, 0], [0, 1, 0], [0, 0, 1], [0, 0, 7]).height([0, 0, 2]), 7)

    def test_intersect(self):
        top = frame([1, 0, 0], [0, 1, 0], [0, 0, 1], [0, 0, 10])
        side = frame([0, 1, 0], [0, 0, 1], [1, 0, 0], [5, 0, 0])
        line = top.intersect(side)
        self.assertIsInstance(line, fm.Frame)
        for a, b in zip(line.origin, [5, 0, 10]):
            self.assertAlmostEqual(a, b)
        self.assertEqual([abs(c) for c in line.x], [0, 1, 0])
        self.assertEqual(line.normal, [0, 0, 1])

    def test_intersect_parallel(self):
        a = fm.Frame()
        b = frame([1, 0, 0], [0, 1, 0], [0, 0, 1], [0, 0, 5])
        self.assertIsNone(a.intersect(b))

    def test_zero_direction(self):
        with self.assertRaises(ValueError):
            fm.Frame().is_facing([0, 0, 0])


class FaceListTests(unittest.TestCase):
    def test_facing(self):
        up = step_faces().facing(Z)
        self.assertIsInstance(up, fm.FaceList)
        self.assertEqual([f.name for f in up], ["top_small", "top_big"])

    def test_facing_tolerance(self):
        self.assertEqual(len(step_faces().facing(Z, tol_deg=60)), 3)  # includes slope

    def test_facing_max_along(self):
        self.assertEqual(step_faces().facing(Z).max_along(Z).name, "top_small")

    def test_max_along_alone_differs(self):
        # without facing(), the higher slope wins
        self.assertEqual(step_faces().max_along(Z).name, "slope")

    def test_sort_along_and_slice(self):
        s = step_faces().sort_along(Z)
        self.assertEqual([f.name for f in s], ["bottom", "side", "top_big", "top_small", "slope"])
        self.assertIsInstance(s[-2:], fm.FaceList)
        self.assertEqual(s[-2].name, "top_small")

    def test_max_along_empty(self):
        with self.assertRaises(ValueError):
            step_faces().facing([1, 1, 1]).max_along(Z)


if __name__ == "__main__":
    unittest.main()
