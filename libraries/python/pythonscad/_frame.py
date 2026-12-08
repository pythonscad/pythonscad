"""Frame and FaceList: geometric helpers for handles and ``faces()``.

A :class:`Frame` is a 4x4 row-major matrix (a list of 4 rows) read as a
local coordinate system:

* columns 0, 1, 2 are the local X, Y and Z axes,
* column 3 is the origin.

The same frame can be read in several ways, depending on context:

* as a **point** with orientation: its origin (this is what handles are),
* as a **plane**: the local XY plane, with the local Z axis as normal
  (this is what each element of ``faces()`` carries),
* as a **line**: the local X axis through the origin (this is what each
  element of ``edges()`` carries, and what :meth:`Frame.intersect` returns).

:class:`Frame` subclasses :class:`list`, so it is accepted everywhere a
plain 4x4 matrix list is accepted and compares equal to one.

:class:`FaceList` is the list returned by ``faces()``. It subclasses
:class:`list` and adds selection methods such as :meth:`FaceList.facing`
and :meth:`FaceList.max_along`.

The C extension wraps its results in these classes when this module can
be imported and falls back to plain lists otherwise. This module has no
dependencies (no NumPy, no ``_openscad``), so it can be loaded directly
by file path for unit testing.
"""

from __future__ import annotations

import math as _math
from typing import Any, Iterable, Optional, Sequence

__all__ = ["Frame", "FaceList"]


def _dot(a: Sequence[float], b: Sequence[float]) -> float:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _cross(a: Sequence[float], b: Sequence[float]) -> list[float]:
    return [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]


def _unit(v: Sequence[float]) -> list[float]:
    length = _math.sqrt(_dot(v, v))
    if length == 0.0:
        raise ValueError("direction vector must not be zero")
    return [v[0] / length, v[1] / length, v[2] / length]


class Frame(list):
    """4x4 matrix interpreted as a local coordinate system."""

    __slots__ = ()

    def __init__(self, rows: Iterable[Iterable[float]] = None):
        if rows is None:
            rows = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]
        rows = [[float(x) for x in row] for row in rows]
        if len(rows) != 4 or any(len(row) != 4 for row in rows):
            raise ValueError("Frame needs a 4x4 matrix")
        super().__init__(rows)

    def _col(self, i: int) -> list[float]:
        return [self[0][i], self[1][i], self[2][i]]

    @property
    def origin(self) -> list[float]:
        """Origin of the frame (column 3)."""
        return self._col(3)

    @property
    def x(self) -> list[float]:
        """Local X axis, normalized. Line direction when read as a line."""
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
        """Plane normal when read as a plane (same as :attr:`z`)."""
        return self.z

    def is_facing(self, d: Sequence[float], tol_deg: float = 1.0) -> bool:
        """True if the normal deviates at most ``tol_deg`` degrees from ``d``."""
        return _dot(self.normal, _unit(d)) >= _math.cos(_math.radians(tol_deg))

    def height(self, d: Sequence[float]) -> float:
        """Position of the origin along direction ``d``."""
        return _dot(self.origin, _unit(d))

    def intersect(self, other: Sequence[Sequence[float]], eps: float = 1e-9) -> Optional["Frame"]:
        """Intersect two frames read as planes.

        Returns the line of intersection as a Frame (local X = line
        direction, origin = point of the line closest to the world origin,
        local Z = normal of ``self``), or None if the planes are parallel.
        """
        other = other if isinstance(other, Frame) else Frame(other)
        n1, n2 = self.normal, other.normal
        u = _cross(n1, n2)
        if _dot(u, u) < eps:
            return None
        d1, d2, c = _dot(n1, self.origin), _dot(n2, other.origin), _dot(n1, n2)
        k = 1.0 - c * c
        p = [((d1 - d2 * c) * a + (d2 - d1 * c) * b) / k for a, b in zip(n1, n2)]
        x = _unit(u)
        z = n1
        y = _cross(z, x)
        return Frame(
            [
                [x[0], y[0], z[0], p[0]],
                [x[1], y[1], z[1], p[1]],
                [x[2], y[2], z[2], p[2]],
                [0.0, 0.0, 0.0, 1.0],
            ]
        )


def _frame_of(face: Any) -> Frame:
    """Frame of a face object returned by ``faces()``."""
    mat = face["matrix"]
    if mat is None:
        raise TypeError("face has no matrix (not created by faces()?)")
    return mat if isinstance(mat, Frame) else Frame(mat)


class FaceList(list):
    """List of faces as returned by ``faces()``, with selection methods.

    Filters return a new FaceList, selectors return a single face.
    """

    __slots__ = ()

    def __getitem__(self, i):
        result = super().__getitem__(i)
        # keep the type for slices, e.g. faces.sort_along(Z)[-2:]
        return FaceList(result) if isinstance(i, slice) else result

    def facing(self, d: Sequence[float], tol_deg: float = 1.0) -> "FaceList":
        """Faces whose normal deviates at most ``tol_deg`` degrees from ``d``."""
        return FaceList(f for f in self if _frame_of(f).is_facing(d, tol_deg))

    def sort_along(self, d: Sequence[float]) -> "FaceList":
        """Faces sorted by position along ``d``, lowest first."""
        return FaceList(sorted(self, key=lambda f: _frame_of(f).height(d)))

    def max_along(self, d: Sequence[float]) -> Any:
        """The face lying furthest in direction ``d``."""
        if len(self) == 0:
            raise ValueError("max_along() on an empty FaceList")
        return max(self, key=lambda f: _frame_of(f).height(d))
