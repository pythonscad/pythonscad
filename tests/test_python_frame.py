#!/usr/bin/env python3
"""Unit tests for ``pythonscad._frame`` (Frame and FrameList).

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

X, Y, Z = [1, 0, 0], [0, 1, 0], [0, 0, 1]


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


def point(o):
    return frame(X, Y, Z, o)


class FakeObj:
    """Stand-in for a faces()/edges() element: only supports obj["matrix"]."""

    def __init__(self, name, mat):
        self.name = name
        self.mat = mat

    def __getitem__(self, key):
        return self.mat if key == "matrix" else None


def step_faces():
    # big block 0..10 high, small block on top up to 15, a roof slope at 20
    return fm.FrameList(
        [
            FakeObj("top_small", frame(X, Y, Z, [0, 0, 15])),
            FakeObj("top_big", frame(X, Y, Z, [0, 0, 10])),
            FakeObj("bottom", frame(X, [0, -1, 0], [0, 0, -1], [0, 0, 0])),
            FakeObj("side", frame(Y, Z, X, [5, 0, 5])),
            # plain list matrix, as returned without the C wrapper
            FakeObj("slope", [[1, 0, 0, 0], [0, 0.6, -0.8, 0], [0, 0.8, 0.6, 20], [0, 0, 0, 1]]),
        ]
    )


class VecAssert(unittest.TestCase):
    def assertVec(self, a, b, places=9):
        self.assertEqual(len(a), len(b))
        for u, v in zip(a, b):
            self.assertAlmostEqual(u, v, places=places)


class FrameReadingTests(VecAssert):
    def test_is_list(self):
        f = fm.Frame()
        self.assertIsInstance(f, list)
        self.assertEqual(f, [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])

    def test_rejects_bad_shape(self):
        with self.assertRaises(ValueError):
            fm.Frame([[1, 0, 0], [0, 1, 0], [0, 0, 1]])

    def test_properties(self):
        f = frame([2, 0, 0], Y, [0, 0, 3], [1, 2, 3])
        self.assertEqual(f.origin, [1, 2, 3])
        self.assertEqual(f.x, [1, 0, 0])
        self.assertEqual(f.normal, [0, 0, 1])

    def test_is_facing(self):
        f = fm.Frame()
        self.assertTrue(f.is_facing([0, 0, 5]))
        self.assertFalse(f.is_facing(Y))
        self.assertFalse(f.is_facing([0, 0, -1]))

    def test_is_parallel_both_directions(self):
        f = fm.Frame()
        self.assertTrue(f.is_parallel(X))
        self.assertTrue(f.is_parallel([-3, 0, 0]))
        self.assertFalse(f.is_parallel(Z))

    def test_height(self):
        self.assertAlmostEqual(point([0, 0, 7]).height([0, 0, 2]), 7)

    def test_zero_direction(self):
        with self.assertRaises(ValueError):
            fm.Frame().is_facing([0, 0, 0])

    def test_z_along_x(self):
        f = frame(Y, [-1, 0, 0], Z, [1, 2, 3]).z_along_x()
        self.assertVec(f.z, Y)
        self.assertVec(f.y, [-1, 0, 0])
        self.assertVec(f.x, [0, 0, -1])
        self.assertVec(f.origin, [1, 2, 3])
        self.assertVec(fm._cross(f.x, f.y), f.z)  # right-handed


class IntersectTests(VecAssert):
    top = frame(X, Y, Z, [0, 0, 10])
    side = frame(Y, Z, X, [5, 0, 0])
    front = frame(Z, X, Y, [0, 3, 0])

    def test_plane_plane_line(self):
        line = self.top.intersect(self.side)
        self.assertIsInstance(line, fm.Frame)
        self.assertVec(line.origin, [5, 0, 10])
        self.assertVec([abs(c) for c in line.x], Y)
        self.assertVec(line.normal, Z)

    def test_plane_plane_parallel(self):
        with self.assertRaises(ValueError):
            fm.Frame().intersect(point([0, 0, 5]))

    def test_plane_line_point(self):
        line = frame(Z, X, Y, [2, 3, -4])  # vertical line through (2,3)
        p = self.top.intersect(line=line)
        self.assertVec(p.origin, [2, 3, 10])
        self.assertVec(p.normal, Z)  # axes taken from the plane
        self.assertVec(p.x, X)

    def test_plane_line_parallel(self):
        with self.assertRaises(ValueError):
            self.top.intersect(line=fm.Frame())  # X axis lies in a parallel plane

    def test_three_planes_point(self):
        p = self.top.intersect(self.side, plane2=self.front)
        self.assertVec(p.origin, [5, 3, 10])
        self.assertVec(p.normal, Z)

    def test_three_planes_degenerate(self):
        with self.assertRaises(ValueError):
            self.top.intersect(self.side, plane2=frame(Y, Z, X, [7, 0, 0]))

    def test_accepts_objects_and_lists(self):
        line = self.top.intersect(FakeObj("side", [list(r) for r in self.side]))
        self.assertVec(line.origin, [5, 0, 10])

    def test_bad_arguments(self):
        with self.assertRaises(TypeError):
            self.top.intersect()
        with self.assertRaises(TypeError):
            self.top.intersect(self.side, line=fm.Frame())


class CombineTests(VecAssert):
    def test_point_point_line(self):
        line = point([1, 1, 1]).combine(point=point([4, 5, 1]))
        self.assertVec(line.origin, [1, 1, 1])
        self.assertVec(line.x, [0.6, 0.8, 0])
        self.assertVec(line.normal, Z)  # deterministic: world Z when possible
        self.assertVec(fm._cross(line.x, line.y), line.z)

    def test_point_point_vertical_line(self):
        line = point([0, 0, 0]).combine(point=point([0, 0, 2]))
        self.assertVec(line.x, Z)
        self.assertVec(line.normal, Y)  # falls back to world Y

    def test_point_point_coincide(self):
        with self.assertRaises(ValueError):
            point([1, 2, 3]).combine(point=point([1, 2, 3]))

    def test_point_line_plane(self):
        line = frame(X, Y, Z, [0, 0, 0])  # the world X axis
        pl = point([3, 0, 4]).combine(line=line)
        self.assertVec(pl.origin, [3, 0, 0])  # foot of perpendicular
        self.assertVec(pl.x, X)
        self.assertVec(pl.y, Z)  # towards the point
        self.assertVec(pl.normal, [0, -1, 0])

    def test_point_on_line(self):
        with self.assertRaises(ValueError):
            point([5, 0, 0]).combine(line=fm.Frame())

    def test_three_points_plane(self):
        pl = point([0, 0, 2]).combine(point=point([1, 0, 2]), point2=point([0, 1, 2]))
        self.assertVec(pl.origin, [0, 0, 2])
        self.assertVec(pl.x, X)
        self.assertVec(pl.normal, Z)

    def test_three_points_collinear(self):
        with self.assertRaises(ValueError):
            point([0, 0, 0]).combine(point=point([1, 0, 0]), point2=point([2, 0, 0]))

    def test_roundtrip(self):
        # plane from three points, cut with a line through two points
        pl = point([0, 0, 5]).combine(point=point([1, 0, 5]), point2=point([0, 1, 5]))
        ln = point([2, 3, 0]).combine(point=point([2, 3, 1]))
        self.assertVec(pl.intersect(line=ln).origin, [2, 3, 5])

    def test_bad_arguments(self):
        with self.assertRaises(TypeError):
            point([0, 0, 0]).combine()
        with self.assertRaises(TypeError):
            point([0, 0, 0]).combine(point=fm.Frame(), line=fm.Frame())


class KindTests(VecAssert):
    top = frame(X, Y, Z, [0, 0, 10])
    side = frame(Y, Z, X, [5, 0, 0])
    front = frame(Z, X, Y, [0, 3, 0])

    def test_kind_default_and_validation(self):
        self.assertIsNone(fm.Frame().kind)
        self.assertEqual(fm.Frame(kind="line").kind, "line")
        self.assertEqual(fm.Frame(fm.Frame(kind="point")).kind, "point")  # copy keeps kind
        with self.assertRaises(ValueError):
            fm.Frame(kind="circle")

    def test_results_have_kind(self):
        line = self.top.intersect(self.side)
        self.assertEqual(line.kind, "line")
        self.assertEqual(self.front.intersect(line).kind, "point")
        self.assertEqual(self.top.intersect(self.side, plane2=self.front).kind, "point")
        p, q, r = point([0, 0, 0]), point([1, 0, 0]), point([0, 1, 0])
        self.assertEqual(p.combine(q).kind, "line")
        self.assertEqual(p.combine(q, point2=r).kind, "plane")
        self.assertEqual(point([0, 5, 0]).combine(line).kind, "plane")

    def test_nested_intersect(self):
        # a ∩ (b ∩ c): the inner result is a line, so the outer one is a point
        p = self.top.intersect(self.side.intersect(self.front))
        self.assertEqual(p.kind, "point")
        self.assertVec(p.origin, [5, 3, 10])

    def test_chained_intersect(self):
        # (a ∩ b) ∩ c: line ∩ plane
        p = self.top.intersect(self.side).intersect(self.front)
        self.assertEqual(p.kind, "point")
        self.assertVec(p.origin, [5, 3, 10])
        self.assertVec(p.normal, Y)  # axes from the plane

    def test_combine_positional(self):
        line = point([0, 0, 0]).combine(point([2, 0, 0]))
        self.assertVec(line.x, X)
        a = point([3, 0, 4]).combine(line)
        b = line.combine(point([3, 0, 4]))
        self.assertVec(a.origin, [3, 0, 0])
        self.assertEqual(a, b)

    def test_keyword_overrides_kind(self):
        # an untagged frame used as line via keyword
        p = self.top.intersect(line=frame(Z, X, Y, [2, 3, 0]))
        self.assertVec(p.origin, [2, 3, 10])

    def test_invalid_combinations(self):
        line = self.top.intersect(self.side)
        corner = self.top.intersect(self.side, plane2=self.front)
        with self.assertRaises(TypeError):
            line.intersect(line)
        with self.assertRaises(TypeError):
            corner.intersect(self.top)
        with self.assertRaises(TypeError):
            self.top.intersect(line, plane2=self.front)
        with self.assertRaises(TypeError):
            fm.Frame(kind="plane").combine(point([1, 0, 0]))
        with self.assertRaises(TypeError):
            self.top.intersect(self.side, plane=self.front)


class FaceEdgeTests(VecAssert):
    class Obj(FakeObj):
        def __init__(self, mat, **entries):
            super().__init__("obj", mat)
            self.d = entries

        def __getitem__(self, key):
            return self.d[key] if key in self.d else super().__getitem__(key)

    def test_faces_are_planes_edges_are_lines(self):
        face = self.Obj(frame(X, Y, Z, [0, 0, 10]), face_id=0, neighbors=[])
        edge = self.Obj(frame(Z, X, Y, [2, 3, 0]), edge_id=0)
        self.assertEqual(fm._as_frame(face).kind, "plane")
        self.assertEqual(fm._as_frame(edge).kind, "line")
        self.assertIsNone(fm._as_frame(FakeObj("x", fm.Frame())).kind)
        p = fm._as_frame(face).intersect(edge)
        self.assertVec(p.origin, [2, 3, 10])

    def test_frame_attr_delegation(self):
        face = self.Obj(frame(X, Y, Z, [0, 0, 10]), face_id=0, neighbors=[])
        self.assertVec(fm._frame_attr(face, "normal"), Z)
        self.assertEqual(fm._frame_attr(face, "kind"), "plane")
        side = self.Obj(frame(Y, Z, X, [5, 0, 0]), face_id=1, neighbors=[])
        line = fm._frame_attr(face, "intersect")(side)
        self.assertEqual(line.kind, "line")
        with self.assertRaises(AttributeError):
            fm._frame_attr(face, "origin")  # not delegated
        with self.assertRaises(AttributeError):
            fm._frame_attr(FakeObj("cube", None), "normal")  # no matrix


class FrameListTests(unittest.TestCase):
    def test_facing(self):
        up = step_faces().facing(Z)
        self.assertIsInstance(up, fm.FrameList)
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
        self.assertIsInstance(s[-2:], fm.FrameList)
        self.assertEqual(s[-2].name, "top_small")

    def test_max_along_empty(self):
        with self.assertRaises(ValueError):
            step_faces().facing([1, 1, 1]).max_along(Z)

    def test_where(self):
        low = step_faces().where(lambda f: fm._as_frame(f).height(Z) < 10)
        self.assertIsInstance(low, fm.FrameList)
        self.assertEqual([f.name for f in low], ["bottom", "side"])

    def test_parallel_on_edges(self):
        edges = fm.FrameList(
            [
                FakeObj("along_x", frame(X, Y, Z, [0, 0, 0])),
                FakeObj("along_minus_x", frame([-1, 0, 0], [0, -1, 0], Z, [0, 5, 0])),
                FakeObj("along_y", frame(Y, [-1, 0, 0], Z, [5, 0, 0])),
            ]
        )
        self.assertEqual([e.name for e in edges.parallel(X)], ["along_x", "along_minus_x"])

    def test_neighbors(self):
        class Face(FakeObj):
            def __init__(self, fid, nbs):
                super().__init__("f%d" % fid, fm.Frame())
                self.d = {"face_id": fid, "neighbors": nbs}

            def __getitem__(self, key):
                return self.d[key] if key in self.d else super().__getitem__(key)

        faces = fm.FrameList([Face(0, [1, 2]), Face(1, [0]), Face(2, [0, 3]), Face(3, [2])])
        nb = faces.neighbors(faces[0])
        self.assertIsInstance(nb, fm.FrameList)
        self.assertEqual([f.name for f in nb], ["f1", "f2"])
        # filtered list: only neighbors still present
        self.assertEqual([f.name for f in faces[2:].neighbors(faces[2])], ["f3"])
        # plain frames in the list are skipped
        mixed = fm.FrameList([fm.Frame(), faces[1]])
        self.assertEqual([f.name for f in mixed.neighbors(faces[0])], ["f1"])
        with self.assertRaises(TypeError):
            faces.neighbors(fm.Frame())

    def test_plain_frames(self):
        frames = fm.FrameList([point([0, 0, 1]), point([0, 0, 3]), point([0, 0, 2])])
        self.assertEqual(frames.max_along(Z).origin, [0, 0, 3])


if __name__ == "__main__":
    unittest.main()
