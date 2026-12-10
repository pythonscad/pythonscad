"""Frame and FrameList: geometric helpers for handles, ``faces()`` and ``edges()``.

A :class:`Frame` is a 4x4 row-major matrix (a list of 4 rows) read as a
local coordinate system:

* columns 0, 1, 2 are the local X, Y and Z axes,
* column 3 is the origin.

The same frame can be read as

* a **point** (with orientation): its origin. Handles are points.
* a **line**: the local X axis through the origin. Elements of ``edges()``
  are lines, matching ``edge()``, which lies on the local X axis.
* a **plane**: the local XY plane, with the local Z axis as normal.
  Elements of ``faces()`` are planes.

Which reading is used is stated by the method or keyword name:

* ``normal``, ``is_facing()``, ``facing()``: plane reading (Z)
* ``x``, ``parallel()``: line reading (X)
* ``origin``, ``height()``, ``sort_along()``, ``max_along()``: point reading

``FrameList.neighbors()`` is the one exception: it uses the edge adjacency
that ``faces()`` records on each face, not the frames.

For construction, a frame may also carry a ``kind`` ("point", "line",
"plane"). Results of ``intersect()``/``combine()`` have it, faces count as
planes and edges as lines. Frames without kind are read as planes by
``intersect()`` and as points by ``combine()``; keywords force the reading.

==========================================  ======
call                                        result
==========================================  ======
``plane.intersect(plane2)``                 line
``plane.intersect(line)``                   point
``line.intersect(plane)``                   point
``plane.intersect(p2, plane2=p3)``          point
``point.combine(point2)``                   line
``point.combine(line)``                     plane
``line.combine(point)``                     plane
``point.combine(q, point2=r)``              plane
==========================================  ======

Faces and edges offer ``intersect``, ``combine``, ``normal``, ``height``,
``is_facing``, ``is_parallel``, ``z_along_x`` and ``kind`` directly, so
``a.intersect(b.intersect(c))`` works on faces.

Results keep as much orientation of ``self`` as possible. Degenerate input
(parallel, collinear, point on line) raises :class:`ValueError`; the
tolerance is the module constant :data:`EPS`.

:class:`FrameList` is the list returned by ``faces()`` and ``edges()``. Its
methods only look at the frames of its elements, so it works for faces,
edges and plain frames alike.

Both classes subclass :class:`list`, so they are accepted everywhere a plain
list is accepted. The C extension wraps its results in these classes when
this module can be imported and falls back to plain lists otherwise. This
module has no dependencies (no NumPy, no ``_openscad``), so it can be loaded
directly by file path for unit testing.
"""

from __future__ import annotations

import math as _math
from typing import Any, Callable, Generic, Iterable, Literal, Optional, Sequence, SupportsIndex, TypeVar, overload

__all__ = ["EPS", "Frame", "FrameList", "Kind"]

_T = TypeVar("_T")

#: What a frame stands for, if known.
Kind = Literal["point", "line", "plane"]
_KINDS = ("point", "line", "plane")

#: Tolerance for degenerate cases (lengths and normalized dot/cross products).
EPS = 1e-9


def _dot(a: Sequence[float], b: Sequence[float]) -> float:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _cross(a: Sequence[float], b: Sequence[float]) -> list[float]:
    return [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]


def _sub(a: Sequence[float], b: Sequence[float]) -> list[float]:
    return [a[0] - b[0], a[1] - b[1], a[2] - b[2]]


def _add_scaled(a: Sequence[float], s: float, b: Sequence[float]) -> list[float]:
    return [a[0] + s * b[0], a[1] + s * b[1], a[2] + s * b[2]]


def _norm(v: Sequence[float]) -> float:
    return _math.sqrt(_dot(v, v))


def _unit(v: Sequence[float]) -> list[float]:
    length = _norm(v)
    if length < EPS:
        raise ValueError("direction vector must not be zero")
    return [v[0] / length, v[1] / length, v[2] / length]


def _from_axes(
    x: Sequence[float], y: Sequence[float], z: Sequence[float], o: Sequence[float], kind: Optional[Kind] = None
) -> "Frame":
    return Frame(
        [
            [x[0], y[0], z[0], o[0]],
            [x[1], y[1], z[1], o[1]],
            [x[2], y[2], z[2], o[2]],
            [0.0, 0.0, 0.0, 1.0],
        ],
        kind,
    )


def _normal_for(x: Sequence[float]) -> list[float]:
    """Deterministic unit vector perpendicular to unit vector ``x``.

    World Z projected perpendicular to ``x``; world Y if ``x`` is close to Z.
    """
    ref = [0.0, 0.0, 1.0] if abs(x[2]) < 0.9 else [0.0, 1.0, 0.0]
    return _unit(_add_scaled(ref, -_dot(ref, x), x))


def _int_entry(obj: Any, key: str) -> Optional[int]:
    """``obj[key]`` if it is an int (face/edge ids), None for anything else."""
    if isinstance(obj, (list, tuple)):
        return None
    try:
        value = obj[key]
    except (KeyError, TypeError, IndexError):
        return None
    return value if isinstance(value, int) else None


def _face_id(obj: Any) -> Optional[int]:
    """``obj["face_id"]`` for faces from faces(), None for anything else."""
    return _int_entry(obj, "face_id")


def _as_frame(obj: Any) -> "Frame":
    """Frame of a Frame, a 4x4 list or an object with ``obj["matrix"]``.

    Faces from faces() give a frame of kind "plane", edges from edges() one
    of kind "line".
    """
    if isinstance(obj, Frame):
        return obj
    if isinstance(obj, (list, tuple)):
        return Frame(obj)
    try:
        mat = obj["matrix"]
    except (KeyError, TypeError, IndexError):
        mat = None
    if mat is None:
        raise TypeError("expected a Frame, a 4x4 matrix or an object with a matrix")
    kind: Optional[Kind] = None
    if _int_entry(obj, "face_id") is not None:
        kind = "plane"
    elif _int_entry(obj, "edge_id") is not None:
        kind = "line"
    return Frame(mat, kind)


def _pick(name: str, given: Sequence[tuple[Any, Optional[Kind]]]) -> tuple["Frame", Optional[Kind]]:
    """The one argument given, as a frame, and the kind its keyword forces."""
    present = [(arg, forced) for arg, forced in given if arg is not None]
    if len(present) != 1:
        raise TypeError("%s() takes exactly one frame (positional or as keyword)" % name)
    arg, forced = present[0]
    return _as_frame(arg), forced


class Frame(list[list[float]]):
    """4x4 matrix interpreted as a local coordinate system.

    ``kind`` optionally records what the frame stands for ("point", "line"
    or "plane"). It is set on results of intersect()/combine() and on frames
    of faces and edges, and decides how a frame given as positional argument
    is read. It is a hint only: frames coming back from transformations have
    ``kind`` None, and keywords (``line=``, ``point=`` ...) always override.
    """

    __slots__ = ("kind",)
    kind: Optional[Kind]

    def __init__(self, rows: Optional[Iterable[Iterable[float]]] = None, kind: Optional[Kind] = None):
        if kind is None and isinstance(rows, Frame):
            kind = rows.kind
        if kind is not None and kind not in _KINDS:
            raise ValueError("kind must be one of %s or None" % ", ".join(_KINDS))
        if rows is None:
            rows = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]
        rows = [[float(x) for x in row] for row in rows]
        if len(rows) != 4 or any(len(row) != 4 for row in rows):
            raise ValueError("Frame needs a 4x4 matrix")
        super().__init__(rows)
        self.kind = kind

    # --- readings ---------------------------------------------------------

    def _col(self, i: int) -> list[float]:
        return [self[0][i], self[1][i], self[2][i]]

    @property
    def origin(self) -> list[float]:
        """Origin of the frame (column 3). Point reading."""
        return self._col(3)

    @property
    def x(self) -> list[float]:
        """Local X axis, normalized. Direction in the line reading."""
        return _unit(self._col(0))

    @property
    def y(self) -> list[float]:
        """Local Y axis, normalized."""
        return _unit(self._col(1))

    @property
    def z(self) -> list[float]:
        """Local Z axis, normalized."""
        return _unit(self._col(2))

    @property
    def normal(self) -> list[float]:
        """Normal in the plane reading (same as :attr:`z`)."""
        return self.z

    def is_facing(self, d: Sequence[float], tol_deg: float = 1.0) -> bool:
        """True if the normal deviates at most ``tol_deg`` degrees from ``d``."""
        return _dot(self.normal, _unit(d)) >= _math.cos(_math.radians(tol_deg))

    def is_parallel(self, d: Sequence[float], tol_deg: float = 1.0) -> bool:
        """True if the X axis is parallel or antiparallel to ``d`` within ``tol_deg``."""
        return abs(_dot(self.x, _unit(d))) >= _math.cos(_math.radians(tol_deg))

    def height(self, d: Sequence[float]) -> float:
        """Position of the origin along direction ``d``."""
        return _dot(self.origin, _unit(d))

    def z_along_x(self) -> "Frame":
        """Same frame rotated +90 degrees about local Y, so local Z points along local X.

        Useful to place Z-oriented objects (cylinder, linear_extrude) along a line.
        """
        x, y, z = self._col(0), self._col(1), self._col(2)
        return _from_axes([-z[0], -z[1], -z[2]], y, x, self.origin)

    # --- construction -----------------------------------------------------

    def intersect(
        self, other: Any = None, *, plane: Any = None, line: Any = None, plane2: Any = None
    ) -> "Frame":
        """Intersect planes and lines.

        ``self`` and a positional ``other`` are read by their ``kind``; a
        frame without kind is read as a plane. Keywords force the reading.

        * plane ∩ plane                        -> line
        * plane ∩ line, line ∩ plane           -> point
        * ``intersect(plane, plane2=p)``       -> point (three planes)
        """
        o, forced = _pick("intersect", [(other, None), (plane, "plane"), (line, "line")])
        okind = forced or o.kind or "plane"
        skind = self.kind or "plane"
        if plane2 is not None:
            if skind != "plane" or okind != "plane":
                raise TypeError("intersect(..., plane2=) needs three planes")
            return self._meet_planes(o, _as_frame(plane2))
        if skind == "plane" and okind == "plane":
            return self._meet_plane(o)
        if skind == "plane" and okind == "line":
            return self._meet_line(o)
        if skind == "line" and okind == "plane":
            return o._meet_line(self)
        raise TypeError("intersect(): cannot intersect a %s with a %s" % (skind, okind))

    def combine(self, other: Any = None, *, point: Any = None, line: Any = None, point2: Any = None) -> "Frame":
        """Combine points and lines.

        ``self`` and a positional ``other`` are read by their ``kind``; a
        frame without kind is read as a point. Keywords force the reading.

        * point + point                        -> line
        * point + line, line + point           -> plane
        * ``combine(point, point2=r)``         -> plane (three points)
        """
        o, forced = _pick("combine", [(other, None), (point, "point"), (line, "line")])
        okind = forced or o.kind or "point"
        skind = self.kind or "point"
        if point2 is not None:
            if skind != "point" or okind != "point":
                raise TypeError("combine(..., point2=) needs three points")
            return self._join_points(o, _as_frame(point2))
        if skind == "point" and okind == "point":
            return self._join_point(o)
        if skind == "point" and okind == "line":
            return self._join_line(o)
        if skind == "line" and okind == "point":
            return o._join_line(self)
        raise TypeError("combine(): cannot combine a %s with a %s" % (skind, okind))

    def _meet_plane(self, other: "Frame") -> "Frame":
        # line: X = direction, origin = point closest to world origin, Z = own normal
        n1, n2 = self.normal, other.normal
        u = _cross(n1, n2)
        if _norm(u) < EPS:
            raise ValueError("intersect(): planes are parallel")
        d1, d2, c = _dot(n1, self.origin), _dot(n2, other.origin), _dot(n1, n2)
        k = 1.0 - c * c
        p = [((d1 - d2 * c) * a + (d2 - d1 * c) * b) / k for a, b in zip(n1, n2)]
        x = _unit(u)
        return _from_axes(x, _cross(n1, x), n1, p, "line")

    def _meet_line(self, line: "Frame") -> "Frame":
        # point: origin = intersection, axes from self
        n, xl = self.normal, line.x
        denom = _dot(n, xl)
        if abs(denom) < EPS:
            raise ValueError("intersect(): line is parallel to the plane")
        t = _dot(n, _sub(self.origin, line.origin)) / denom
        return _from_axes(self.x, self.y, n, _add_scaled(line.origin, t, xl), "point")

    def _meet_planes(self, p2: "Frame", p3: "Frame") -> "Frame":
        # point: origin = common point of three planes, axes from self
        n1, n2, n3 = self.normal, p2.normal, p3.normal
        c23, c31, c12 = _cross(n2, n3), _cross(n3, n1), _cross(n1, n2)
        det = _dot(n1, c23)
        if abs(det) < EPS:
            raise ValueError("intersect(): planes have no single common point")
        d1, d2, d3 = _dot(n1, self.origin), _dot(n2, p2.origin), _dot(n3, p3.origin)
        p = [(d1 * a + d2 * b + d3 * c) / det for a, b, c in zip(c23, c31, c12)]
        return _from_axes(self.x, self.y, n1, p, "point")

    def _join_point(self, other: "Frame") -> "Frame":
        # line: origin = self, X = towards other, Z = deterministic normal
        v = _sub(other.origin, self.origin)
        if _norm(v) < EPS:
            raise ValueError("combine(): points coincide")
        x = _unit(v)
        z = _normal_for(x)
        return _from_axes(x, _cross(z, x), z, self.origin, "line")

    def _join_line(self, line: "Frame") -> "Frame":
        # plane: origin = foot of perpendicular, X = line direction, Y = towards self
        xl = line.x
        rel = _sub(self.origin, line.origin)
        foot = _add_scaled(line.origin, _dot(rel, xl), xl)
        v = _sub(self.origin, foot)
        if _norm(v) < EPS:
            raise ValueError("combine(): point lies on the line")
        y = _unit(v)
        return _from_axes(xl, y, _cross(xl, y), foot, "plane")

    def _join_points(self, q: "Frame", r: "Frame") -> "Frame":
        # plane: origin = self, X = towards q, Z = (q-p) x (r-p)
        a, b = _sub(q.origin, self.origin), _sub(r.origin, self.origin)
        if _norm(a) < EPS:
            raise ValueError("combine(): points coincide")
        n = _cross(a, b)
        if _norm(n) < EPS * max(1.0, _norm(a) * _norm(b)):
            raise ValueError("combine(): points are collinear")
        x, z = _unit(a), _unit(n)
        return _from_axes(x, _cross(z, x), z, self.origin, "plane")


class FrameList(list[_T], Generic[_T]):
    """List of frames or of objects carrying a frame (faces, edges).

    Methods only look at the frames of the elements. Filters and sorting
    return a new FrameList (slices too), selectors return one element.
    The element type is kept: ``faces()`` gives ``FrameList[PyOpenSCAD]``.
    """

    __slots__ = ()

    @overload
    def __getitem__(self, i: SupportsIndex) -> _T: ...
    @overload
    def __getitem__(self, i: slice) -> "FrameList[_T]": ...
    def __getitem__(self, i: "SupportsIndex | slice") -> "_T | FrameList[_T]":
        if isinstance(i, slice):
            return FrameList(super().__getitem__(i))
        return super().__getitem__(i)

    def where(self, pred: Callable[[_T], bool]) -> "FrameList[_T]":
        """Elements for which ``pred(element)`` is true."""
        return FrameList(e for e in self if pred(e))

    def facing(self, d: Sequence[float], tol_deg: float = 1.0) -> "FrameList[_T]":
        """Elements whose normal (Z) deviates at most ``tol_deg`` degrees from ``d``."""
        return FrameList(e for e in self if _as_frame(e).is_facing(d, tol_deg))

    def parallel(self, d: Sequence[float], tol_deg: float = 1.0) -> "FrameList[_T]":
        """Elements whose direction (X) is parallel or antiparallel to ``d``."""
        return FrameList(e for e in self if _as_frame(e).is_parallel(d, tol_deg))

    def sort_along(self, d: Sequence[float]) -> "FrameList[_T]":
        """Elements sorted by origin position along ``d``, lowest first."""
        return FrameList(sorted(self, key=lambda e: _as_frame(e).height(d)))

    def neighbors(self, face: Any) -> "FrameList[_T]":
        """Faces of this list sharing an edge with ``face``.

        Uses the ``["face_id"]`` and ``["neighbors"]`` entries that
        ``faces()`` stores on each face, so it also works on filtered lists
        (only neighbors still in the list are returned) and after the faces
        were transformed.
        """
        try:
            ids = set(face["neighbors"])
        except (KeyError, TypeError, IndexError):
            ids = None
        if ids is None:
            raise TypeError("neighbors() needs a face returned by faces()")
        return FrameList(e for e in self if _face_id(e) in ids)

    def max_along(self, d: Sequence[float]) -> _T:
        """The element whose origin lies furthest in direction ``d``."""
        if len(self) == 0:
            raise ValueError("max_along() on an empty FrameList")
        return max(self, key=lambda e: _as_frame(e).height(d))


#: Frame members that faces and edges offer directly (face.intersect(...)).
_DELEGATED = frozenset(
    {"intersect", "combine", "normal", "height", "is_facing", "is_parallel", "z_along_x", "kind"}
)


def _frame_attr(obj: Any, name: str) -> Any:
    """Attribute ``name`` of the frame of ``obj``; used by the C extension
    for faces and edges. Raises AttributeError if not applicable."""
    if name not in _DELEGATED:
        raise AttributeError(name)
    try:
        frame = _as_frame(obj)
    except (TypeError, ValueError):
        raise AttributeError(name) from None
    return getattr(frame, name)
