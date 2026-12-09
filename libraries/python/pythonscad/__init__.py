"""PythonSCAD public API.

Strict superset of :mod:`openscad`.

This package re-exports :mod:`openscad` rather than :mod:`_openscad`
directly, so any pure-Python implementation or override added in
:mod:`openscad` is automatically picked up.

The three-module layout is:

* :mod:`_openscad`  - C extension (low level, implementation detail).
* :mod:`openscad`   - ``_openscad`` + OpenSCAD-compatible pure-Python
  additions/overrides.
* :mod:`pythonscad` - this module: ``openscad`` + PythonSCAD-only
  extensions.

Switching a script between ``from openscad import *`` and
``from pythonscad import *`` requires no other code changes.
"""

from __future__ import annotations

import typing as _typing

from openscad import *  # noqa: F401,F403
from openscad import (  # noqa: F401
    ChildIterator,
    ChildRef,
    Openscad,
)
if _typing.TYPE_CHECKING:
    from openscad import PyOpenSCAD

from ._vectors import (  # noqa: F401
    HAS_NUMPY,
    Matrix4x4,
    Vector1,
    Vector2,
    Vector3,
)
from ._frame import (  # noqa: F401
    Frame,
    FrameList,
)

# Convention: any module-level import that is NOT meant to be part of
# the public `pythonscad` API must be aliased with a leading underscore
# (e.g. ``import os as _os``). Without the underscore the name is
# re-exported by ``from pythonscad import *``, leaks into IDE
# auto-complete, and shows up in the public stub. The unaliased
# re-exports above this line are deliberately public; everything below
# is internal helper machinery.
import math as _math
import os as _os
import sys as _sys
import warnings as _warnings
import collections.abc as _collections_abc
import _openscad as _openscad_core


class Customizer(_collections_abc.Mapping[str, _typing.Any]):
    """Container for PythonSCAD Customizer parameters.

    Parameters added to this container are registered with the GUI without
    creating variables in the script's global namespace. The container is a
    read-only mapping from parameter names to their current effective values.
    Use :meth:`group` to place parameters on named Customizer tabs.
    """

    def __init__(self) -> None:
        self._values: dict[str, _typing.Any] = {}
        self._parameter_groups: dict[str, str | None] = {}
        self._groups: dict[str, _CustomizerGroup] = {}

    def __getitem__(self, name: str) -> _typing.Any:
        return self._values[name]

    def __iter__(self) -> _typing.Iterator[str]:
        return iter(self._values)

    def __len__(self) -> int:
        return len(self._values)

    def add_parameter(
        self,
        name: str,
        default: _typing.Any,
        description: str | None = None,
        range: _typing.Any = None,
        step: float | None = None,
        max_length: int | None = None,
        options: list[_typing.Any] | dict[_typing.Any, str] | None = None,
    ) -> _typing.Any:
        """Register an ungrouped parameter and return its effective value."""
        return self._add_parameter(
            name,
            default,
            description=description,
            group=None,
            range=range,
            step=step,
            max_length=max_length,
            options=options,
        )

    def group(self, title: str) -> "_CustomizerGroup":
        """Return a cached view that registers parameters on *title*'s tab."""
        if not isinstance(title, str):
            raise TypeError("Customizer group title must be a string")
        if not title:
            raise ValueError("Customizer group title must not be empty")
        if title not in self._groups:
            self._groups[title] = _CustomizerGroup(self, title)
        return self._groups[title]

    def _add_parameter(
        self,
        name: str,
        default: _typing.Any,
        *,
        description: str | None,
        group: str | None,
        range: _typing.Any,
        step: float | None,
        max_length: int | None,
        options: list[_typing.Any] | dict[_typing.Any, str] | None,
    ) -> _typing.Any:
        if not isinstance(name, str):
            raise TypeError("Customizer parameter name must be a string")
        if not name:
            raise ValueError("Customizer parameter name must not be empty")
        if name in self._values:
            raise ValueError(f"Customizer parameter {name!r} is already registered")

        kwargs: dict[str, _typing.Any] = {"name": name, "default": default}
        if description is not None:
            kwargs["description"] = description
        if group is not None:
            kwargs["group"] = group
        if range is not None:
            kwargs["range"] = range
        if step is not None:
            kwargs["step"] = step
        if max_length is not None:
            kwargs["max_length"] = max_length
        if options is not None:
            kwargs["options"] = options

        value = _openscad_core._register_parameter(**kwargs)
        self._values[name] = value
        self._parameter_groups[name] = group
        return value


class _CustomizerGroup(_collections_abc.Mapping[str, _typing.Any]):
    """Named group view owned by a :class:`Customizer`."""

    def __init__(self, owner: Customizer, title: str) -> None:
        self._owner = owner
        self._title = title

    def __getitem__(self, name: str) -> _typing.Any:
        if self._owner._parameter_groups.get(name) != self._title:
            raise KeyError(name)
        return self._owner[name]

    def __iter__(self) -> _typing.Iterator[str]:
        return (
            name
            for name in self._owner
            if self._owner._parameter_groups[name] == self._title
        )

    def __len__(self) -> int:
        return sum(
            group == self._title for group in self._owner._parameter_groups.values()
        )

    def add_parameter(
        self,
        name: str,
        default: _typing.Any,
        description: str | None = None,
        range: _typing.Any = None,
        step: float | None = None,
        max_length: int | None = None,
        options: list[_typing.Any] | dict[_typing.Any, str] | None = None,
    ) -> _typing.Any:
        """Register a parameter in this group and return its effective value."""
        return self._owner._add_parameter(
            name,
            default,
            description=description,
            group=self._title,
            range=range,
            step=step,
            max_length=max_length,
            options=options,
        )


def _normalize_filename_key(filename: str) -> str:
    """Return a comparison key that matches what the OS uses for filenames.

    * :func:`os.path.normpath` collapses ``foo/../bar`` aliases and redundant
      separators on every OS.
    * :func:`os.path.normcase` lowercases and unifies separators on Windows;
      it is a no-op on POSIX.
    * On ``darwin`` we additionally apply :meth:`str.casefold` because the
      default macOS APFS volume is case-insensitive but :func:`os.path.normcase`
      is identity on POSIX. The trade-off is that case-sensitive APFS users
      see a false-positive collision rejection, which is the safer direction.

    On Linux the result is just ``os.path.normpath(filename)``, so two items
    differing only in case (``"a.stl"`` vs ``"A.stl"``) coexist as expected.
    """
    key = _os.path.normcase(_os.path.normpath(filename))
    if _sys.platform == "darwin":
        key = key.casefold()
    return key


_MultiToolExporterItem = _typing.Union[
    tuple[str, _typing.Any],
    tuple[str, _typing.Any, bool],
]


class MultiToolExporter(list[_MultiToolExporterItem]):
    """List-based helper for exporting multi-tool / multi-color 3D models.

    Each item in the list is a ``(name, object)`` or ``(name, object, export)``
    tuple, where ``name`` is a label used to build the output filename,
    ``object`` is a PythonSCAD geometry, and ``export`` is an optional
    ``bool`` (default ``True``) controlling whether the item is written to
    disk or shown in the preview. Items with ``export=False`` are *cutters*:
    they still participate in cumulative subtraction for every earlier item,
    but are omitted from :meth:`parts`, :meth:`show`, and all export paths.

    Item order matches :func:`dict.items` and the multi-object form of
    :func:`export` (``export({"part1": obj1, "part2": obj2}, "out.3mf")``),
    so a :class:`MultiToolExporter` and a ``dict`` of parts are
    interchangeable: ``exporter = MultiToolExporter(..., items=parts.items())``
    and ``parts = dict(exporter.parts())``.

    Semantics
    ---------
    For each index ``i`` in the list, the exporter produces the geometry
    obtained by taking ``self[i]``'s object and subtracting every later
    item's object from it — including later items with ``export=False``.
    Cutters therefore affect only earlier list entries; ordering semantics
    are unchanged. Overlapping regions are assigned to exactly one exported
    part: **later entries "win" over earlier ones**, so each part only keeps
    the volume not claimed by any subsequent item. The last list entry is
    emitted as-is (no degenerate one-child ``difference`` node) when it is
    exportable and therefore "wins" everything that overlaps with it.

    Attributes:
        prefix: Default string prepended to each per-file output filename.
            Typically a path and/or base name, e.g. ``"out/model-"``. Prefer
            passing ``prefix`` to :meth:`export` instead of the constructor.
        suffix: Default string appended to each per-file output filename,
            typically the file extension, e.g. ``".stl"`` or ``".3mf"``.
            Prefer passing ``suffix`` to :meth:`export` instead of the
            constructor.
        mkdir: Default whether to create each output file's parent directory
            (with :func:`os.makedirs`) before exporting. Defaults to
            ``False``. Filenames without a directory component are exported
            as-is, no error is raised. Prefer passing ``mkdir`` to
            :meth:`export` instead of the constructor.

    Validation
    ----------
    Items are validated on insertion (constructor argument, :meth:`append`,
    :meth:`extend`, :meth:`insert`, ``self[i] = ...``). A :class:`TypeError`
    is raised if the item is not a 2- or 3-tuple of ``(str, object)`` or
    ``(str, object, bool)``, and a :class:`ValueError` is raised if the name
    is empty. The optional third element must be an actual :class:`bool`
    (``0``/``1`` and other truthy values are rejected).

    Output paths must be unique among *exportable* items: at :meth:`export`
    time, every exportable item's full ``f"{prefix}{name}{suffix}"`` filename
    is normalised with :func:`os.path.normcase` and :func:`os.path.normpath`
    (plus :meth:`str.casefold` on macOS) and any collision raises
    :class:`ValueError`. Hidden (``export=False``) duplicate names are
    allowed. This rejects raw duplicate exportable names on every platform,
    plus path aliases such as ``"a/../b"`` vs ``"b"``, plus case-only
    collisions (``"a.stl"`` vs ``"A.stl"``) on Windows and macOS where the
    destination filesystem is typically case-insensitive. On Linux such
    pairs are accepted because the kernel treats them as distinct files.

    Example:
        >>> # Append base/background parts first; later entries "win" overlap.
        >>> exporter = MultiToolExporter()
        >>> exporter.append(("base", base_geometry))
        >>> exporter.append(("overlay", overlay_geometry))
        >>> exporter.export(prefix="out/flag-", suffix=".stl", mkdir=True)
        >>> exporter.export(single_file="out/flag.3mf")  # one multi-object 3MF
    """

    prefix: str
    suffix: str
    mkdir: bool

    def __init__(
        self,
        prefix: str | None = None,
        suffix: str | None = None,
        mkdir: bool | None = None,
        items: _typing.Iterable[_MultiToolExporterItem] = (),
    ):
        """Initialize a (possibly empty) MultiToolExporter.

        Args:
            prefix: Default string prepended to each per-file output
                filename. Optional; prefer ``export(prefix=...)``. Passing
                a value (including ``""``) emits :class:`DeprecationWarning`.
            suffix: Default string appended to each per-file output
                filename, usually the file extension. Optional; prefer
                ``export(suffix=...)``. Passing a value (including ``""``)
                emits :class:`DeprecationWarning`.
            mkdir: Default whether to create output directories before
                exporting. Optional; prefer ``export(mkdir=...)``. Passing
                a value (including ``False``) emits :class:`DeprecationWarning`.
            items: Optional iterable of initial ``(name, object)`` or
                ``(name, object, export)`` tuples (e.g. ``a_dict.items()``).
                Each item is validated as if it were appended.

        Raises:
            TypeError: If any item in ``items`` is not a valid 2- or 3-tuple.
            ValueError: If any name in ``items`` is empty.
        """
        if prefix is not None or suffix is not None or mkdir is not None:
            _warnings.warn(
                "Passing prefix/suffix/mkdir to MultiToolExporter() is "
                "deprecated; pass them to export() instead "
                "(e.g. export(prefix=..., suffix=..., mkdir=...) or "
                "export(single_file=...)).",
                DeprecationWarning,
                stacklevel=2,
            )
        super().__init__()
        self.prefix = "" if prefix is None else prefix
        self.suffix = "" if suffix is None else suffix
        self.mkdir = False if mkdir is None else mkdir
        for item in items:
            self.append(item)

    @staticmethod
    def _validate_item(item: _typing.Any) -> _MultiToolExporterItem:
        """Return ``item`` if it is a valid exporter entry tuple.

        Accepts ``(name, object)`` 2-tuples and ``(name, object, export)``
        3-tuples. The input shape is preserved (2-tuples are not normalised
        to 3-tuples).

        Raises:
            TypeError: If ``item`` is not a 2- or 3-tuple whose first
                element is a string and whose optional third element is a
                :class:`bool`. Lists and other sequences are rejected.
            ValueError: If the name is empty.
        """
        if not isinstance(item, tuple) or len(item) not in (2, 3):
            raise TypeError(
                f"MultiToolExporter items must be (name, object) or "
                f"(name, object, export) tuples, got {type(item).__name__}: "
                f"{item!r}"
            )
        name = item[0]
        if not isinstance(name, str):
            raise TypeError(
                f"MultiToolExporter item name must be a str, "
                f"got {type(name).__name__}: {name!r}"
            )
        if not name:
            raise ValueError("MultiToolExporter item name must be a non-empty string")
        if len(item) == 3 and type(item[2]) is not bool:
            raise TypeError(
                f"MultiToolExporter item export flag must be a bool, "
                f"got {type(item[2]).__name__}: {item[2]!r}"
            )
        return item

    @staticmethod
    def _item_export(item: _MultiToolExporterItem) -> bool:
        """Return whether ``item`` should appear in export/preview output."""
        return True if len(item) == 2 else item[2]

    def append(self, item: _MultiToolExporterItem) -> None:
        """Append a validated ``(name, object)`` or ``(name, object, export)`` tuple."""
        super().append(self._validate_item(item))

    def extend(self, items: _typing.Iterable[_MultiToolExporterItem]) -> None:
        """Append each validated item tuple from ``items``.

        Atomic: every item is validated *before* anything is appended, so a
        bad item in the middle of the iterable leaves the exporter unchanged.
        """
        validated = [self._validate_item(item) for item in items]
        super().extend(validated)

    def insert(
        self, index: _typing.SupportsIndex, item: _MultiToolExporterItem
    ) -> None:
        """Insert a validated item tuple at ``index``."""
        super().insert(index, self._validate_item(item))

    @_typing.overload
    def __setitem__(  # type: ignore[override]
        self,
        index: _typing.SupportsIndex,
        value: _MultiToolExporterItem,
    ) -> None: ...

    @_typing.overload
    def __setitem__(
        self,
        index: slice,
        value: _typing.Iterable[_MultiToolExporterItem],
    ) -> None: ...

    def __setitem__(
        self,
        index: _typing.SupportsIndex | slice,
        value: _MultiToolExporterItem
        | _typing.Iterable[_MultiToolExporterItem],
    ) -> None:
        """Replace one or more items, validating each new entry tuple."""
        if isinstance(index, slice):
            values = _typing.cast(
                _typing.Iterable[_MultiToolExporterItem],
                value,
            )
            super().__setitem__(index, [self._validate_item(v) for v in values])
        else:
            item = _typing.cast(_MultiToolExporterItem, value)
            super().__setitem__(index, self._validate_item(item))

    def __iadd__(
        self, other: _typing.Iterable[_MultiToolExporterItem]
    ) -> "MultiToolExporter":
        """Validate each item then in-place extend (``self += other``).

        Without this override, CPython's ``list.__iadd__`` calls
        ``list_extend`` at the C level and bypasses :meth:`extend`,
        which would let ``self += [bad_item]`` smuggle invalid entries
        past the validation hooks. Validation is atomic: every item in
        ``other`` is checked *before* anything is appended, so a bad
        item in the middle leaves ``self`` unchanged.
        """
        validated = [self._validate_item(item) for item in other]
        return super().__iadd__(validated)

    def _filename(
        self,
        i: int,
        *,
        prefix: str | None = None,
        suffix: str | None = None,
    ) -> str:
        """Return the output filename for part ``i``.

        When ``prefix`` / ``suffix`` are omitted, the instance defaults are
        used (including the empty-string defaults from a no-arg constructor).
        """
        p = self.prefix if prefix is None else prefix
        s = self.suffix if suffix is None else suffix
        return f"{p}{self[i][0]}{s}"

    def _ensure_parent_dir(
        self, filename: str, *, mkdir: bool | None = None
    ) -> None:
        """Create ``filename``'s parent directory if ``mkdir`` is enabled."""
        do_mkdir = self.mkdir if mkdir is None else mkdir
        if not do_mkdir:
            return
        directory = _os.path.dirname(filename)
        if directory:
            _os.makedirs(directory, exist_ok=True)

    def _part(self, i: int):
        """Return the geometry for part ``i``: ``self[i]``'s object minus all later items.

        Every later list entry participates, including ``export=False`` cutters.
        For the last list entry, the object is returned as-is rather than
        wrapped in a one-child ``difference`` node.
        """
        rest = [item[1] for item in self[i:]]
        return rest[0] if len(rest) == 1 else difference(*rest)  # noqa: F405

    def _check_unique_filenames(
        self,
        *,
        prefix: str | None = None,
        suffix: str | None = None,
    ) -> None:
        """Raise :class:`ValueError` if any two items resolve to the same output path.

        The dedup key is the full output filename
        (``f"{prefix}{name}{suffix}"``) normalised by
        :func:`_normalize_filename_key`, so the check rejects raw
        duplicate names plus path aliases (``"a/../b"`` vs ``"b"``) on
        every platform, plus case-only collisions (``"a.stl"`` vs
        ``"A.stl"``) on Windows and macOS where the destination
        filesystem is typically case-insensitive. On Linux such pairs
        are accepted as distinct files.
        """
        seen: dict[str, tuple[str, str]] = {}
        for i in range(len(self)):
            if not self._item_export(self[i]):
                continue
            name = self[i][0]
            filename = self._filename(i, prefix=prefix, suffix=suffix)
            key = _normalize_filename_key(filename)
            if key in seen:
                prev_name, prev_filename = seen[key]
                raise ValueError(
                    f"MultiToolExporter items would write to the same output "
                    f"path: {prev_name!r} -> {prev_filename!r} and "
                    f"{name!r} -> {filename!r}"
                )
            seen[key] = (name, filename)

    def _check_unique_part_names(self) -> None:
        """Raise :class:`ValueError` if part names would collide in a dict export."""
        seen: set[str] = set()
        for item in self:
            if not self._item_export(item):
                continue
            name = item[0]
            if name in seen:
                raise ValueError(
                    f"MultiToolExporter items must have unique names for "
                    f"single-file export: {name!r}"
                )
            seen.add(name)

    def parts(self) -> list[tuple[str, _typing.Any]]:
        """Return the computed ``(name, geometry)`` pairs in declaration order.

        Each geometry is the cumulative-difference result identical to
        what :meth:`export` would write or :meth:`show` would preview:
        for index ``i``, ``self[i]``'s object minus every later item's
        object (including ``export=False`` cutters), with the last list
        entry returned as-is (no degenerate one-child ``difference``
        node). Items with ``export=False`` are omitted from the result.

        This is the programmatic accessor used internally by
        :meth:`export` and :meth:`show`. It is also the natural input
        to the multi-object 3MF export form
        (``export(dict(exporter.parts()), "out.3mf")``).

        Returns:
            A new list of ``(name, computed_geometry)`` tuples for
            exportable items only.
        """
        return [
            (self[i][0], self._part(i))
            for i in range(len(self))
            if self._item_export(self[i])
        ]

    def export(
        self,
        single_file: str | None = None,
        *,
        prefix: str | None = None,
        suffix: str | None = None,
        mkdir: bool | None = None,
    ) -> None:
        """Export parts to per-part files or a single multi-object 3MF.

        By default, exports each result of :meth:`parts` to
        ``f"{prefix}{name}{suffix}"``, using ``prefix`` / ``suffix`` /
        ``mkdir`` from this call when given, otherwise the instance
        defaults. If ``single_file`` is given, exports all parts into that
        one 3MF file using PythonSCAD's multi-object
        ``export({"part": geometry}, "out.3mf")`` form (``prefix`` /
        ``suffix`` are unused in that path).

        If mkdir is enabled (via this call or :attr:`mkdir`), the parent
        directory of each output file is created beforehand (filenames
        without a directory component are skipped silently).

        Raises:
            ValueError: If two or more items would write to the same
                output path (raw duplicate names, path aliases, or, on
                Windows/macOS, case-only collisions). Also raised when
                ``single_file`` is not a ``.3mf`` path, or when duplicate
                part names would collide in the single-file export dict.
        """
        use_prefix = self.prefix if prefix is None else prefix
        use_suffix = self.suffix if suffix is None else suffix
        use_mkdir = self.mkdir if mkdir is None else mkdir

        if single_file is not None:
            if _os.path.splitext(single_file)[1].casefold() != ".3mf":
                raise ValueError(
                    f"MultiToolExporter single-file export only supports .3mf: "
                    f"{single_file!r}"
                )
            if not any(self._item_export(item) for item in self):
                return
            self._check_unique_part_names()
            exportable_parts = self.parts()
            self._ensure_parent_dir(single_file, mkdir=use_mkdir)
            export_multi = _typing.cast(
                _typing.Callable[[_typing.Mapping[str, _typing.Any], str], None],
                globals()["export"],
            )
            export_multi(dict(exportable_parts), single_file)
            return

        self._check_unique_filenames(prefix=use_prefix, suffix=use_suffix)
        export_one = _typing.cast(
            _typing.Callable[[_typing.Any, str], None],
            globals()["export"],
        )
        for name, geometry in self.parts():
            filename = f"{use_prefix}{name}{use_suffix}"
            self._ensure_parent_dir(filename, mkdir=use_mkdir)
            export_one(geometry, filename)

    def show(self, render: bool = False) -> None:
        """Display each part in the PythonSCAD preview.

        Iterates :meth:`parts` and passes each computed geometry to
        :func:`show`, producing a layered preview equivalent to what
        :meth:`export` would write to disk.

        When ``render`` is true, each part is shown as
        ``geometry.render()``, i.e. evaluated to a mesh instead of being
        previewed as a CSG tree. Use this for same-height multi-tool parts:
        OpenCSG previews a ``difference`` whose cutters share the part's
        top and bottom planes with coplanar-face artifacts (holes that look
        see-through, flickering caps). Rendering costs one geometry
        evaluation per part but shows exactly what :meth:`export` writes.
        """
        for _name, geometry in self.parts():
            show(geometry.render() if render else geometry)  # noqa: F405


@_typing.overload
def rounded_cube(
    size: float | list[float],
    r: float,
    *,
    center: bool | None = False,
    fn: float | None = None,
    fa: float | None = None,
    fs: float | None = None,
) -> PyOpenSCAD: ...


@_typing.overload
def rounded_cube(
    size: float | list[float],
    *,
    d: float,
    center: bool | None = False,
    fn: float | None = None,
    fa: float | None = None,
    fs: float | None = None,
) -> PyOpenSCAD: ...


def rounded_cube(
    size: float | list[float],
    r: float | None = None,
    *,
    d: float | None = None,
    center: bool | None = False,
    fn: float | None = None,
    fa: float | None = None,
    fs: float | None = None,
) -> PyOpenSCAD:
    """Create a cube or box with uniformly rounded edges and corners.

    The outer ``size`` includes the rounding. Specify the corner radius with
    exactly one of ``r`` (radius) or ``d`` (diameter); both or neither raise
    :class:`TypeError`.

    Args:
        size: Edge length for a uniform cube, or ``[x, y, z]`` for a box.
        r: Rounding radius. Must be positive. Cannot be used with ``d``.
        d: Rounding diameter. Must be positive. Cannot be used with ``r``.
        center: If ``False`` or ``None`` (the default is ``False``), place the
            rounded cube in the positive octant like ``cube(size)``. If
            ``True``, translate the generated shape so its bounding box is
            centered on the origin.
        fn: Number of fragments for the rounding sphere approximation.
        fa: Minimum angle for each rounding-sphere fragment.
        fs: Minimum size for each rounding-sphere fragment.

    Returns:
        A 3D geometric object.

    Raises:
        TypeError: If neither or both of ``r`` and ``d`` are given, or if
            ``size`` is not a number or a 3-element list.
        ValueError: If ``r``/``d`` is not positive, or any outer dimension
            is not greater than ``2 * radius``.

    Example:
        >>> rounded_cube(20, 2).show()
        >>> rounded_cube([30, 20, 10], d=4).show()
        >>> rounded_cube(20, r=2, fn=100).show()
        >>> rounded_cube([30, 20, 10], r=2, center=True).show()
    """
    if r is not None and d is not None:
        raise TypeError("rounded_cube: specify exactly one of r or d, not both")
    if r is None and d is None:
        raise TypeError("rounded_cube: specify exactly one of r or d")
    if r is not None:
        radius = r
    else:
        assert d is not None
        radius = d / 2

    if radius <= 0:
        raise ValueError("rounded_cube: r and d must be positive")

    if isinstance(size, list):
        if len(size) != 3:
            raise TypeError(
                "rounded_cube: size list must have exactly 3 elements [x, y, z]"
            )
        if any(s <= 2 * radius for s in size):
            raise ValueError(
                "rounded_cube: each size dimension must be greater than 2*radius"
            )
        inner_size = [s - (2 * radius) for s in size]
        center_offset = [s * -0.5 for s in size]
    elif isinstance(size, (int, float)):
        if size <= 2 * radius:
            raise ValueError("rounded_cube: size must be greater than 2*radius")
        inner_size = size - (2 * radius)
        center_offset = [size * -0.5] * 3
    else:
        raise TypeError(
            f"rounded_cube: size must be a number or [x, y, z] list, "
            f"got {type(size).__name__}"
        )

    rounded_box = minkowski(
        cube(inner_size), sphere(r=radius, fn=fn, fa=fa, fs=fs)
    ).translate(
        [radius, radius, radius]
    )
    if center:
        return rounded_box.translate(center_offset)
    return rounded_box


def _loft_prepare(
    solid1: _typing.Any, solid2: _typing.Any, n: int, rot: float
) -> list:
    loft_pts1 = solid1.mesh()[0]  # TODO fix
    loft_pts2 = solid2.mesh()[0]
    loft_ang = []

    for pt in loft_pts1:
        ang = _math.atan2(pt[1], pt[0])
        if ang not in loft_ang:
            loft_ang.append(ang)
    for pt in loft_pts2:
        ang = _math.atan2(pt[1], pt[0]) - rot
        if ang < -_math.pi:
            ang = ang + 2 * _math.pi
        if ang not in loft_ang:
            loft_ang.append(ang)
    for i in range(n):
        ang = _math.pi * (2 * i / n - 1)
        if ang not in loft_ang:
            loft_ang.append(ang)
    loft_ang.sort()

    loft_data = [loft_ang]
    rnd = 0
    for pts in loft_pts1, loft_pts2:
        mags = []

        for ang in loft_ang:
            if rnd == 1:
                ang = ang + rot
                if ang > _math.pi:
                    ang = ang - 2 * _math.pi
            v = [_math.cos(ang), _math.sin(ang)]

            # where does it cut
            mag = 1
            for i in range(len(pts)):
                tail = pts[i]
                head = pts[(i + 1) % len(pts)]
                d = [head[0] - tail[0], head[1] - tail[1]]

                det = d[1] * v[0] - d[0] * v[1]
                if det != 0:
                    a = (tail[0] * v[1] - tail[1] * v[0]) / det
                    if a < 0 or a > 1:
                        continue
                    cut = [tail[0] + a * d[0], tail[1] + a * d[1]]
                    if v[0] != 0:
                        b = cut[0] / v[0]
                    else:
                        b = cut[1] / v[1]
                    if b < 0:
                        continue
                    mag = _math.sqrt(cut[0] * cut[0] + cut[1] * cut[1])
            mags.append(mag)
        rnd = rnd + 1
        loft_data.append(mags)
    return loft_data


def _loft_func(loft_data: list, loft_height: float, h: float, rot: float) -> list:
    f = h / loft_height
    pts = []
    for i in range(len(loft_data[0])):
        ang = loft_data[0][i] + rot * f
        mag = loft_data[1][i] * (1 - f) + loft_data[2][i] * f
        pts.append([mag * _math.cos(ang), mag * _math.sin(ang)])
    return pts


def loft(
    shape1: PyOpenSCAD,
    shape2: PyOpenSCAD,
    height: float,
    n: int = 20,
    rot: float = 0,
) -> _typing.Callable[[float], list[list[float]]]:
    """Interpolate a cross-section between two 2D shapes.

    Samples the silhouettes of ``shape1`` and ``shape2`` at a shared set
    of angular positions and returns a function that, given a height
    ``h``, linearly interpolates between the two outlines by radius.
    Sweeping the returned function from ``0`` to ``height`` (e.g. with a
    surface/extrude helper) produces a smooth transition between the two
    cross-sections, optionally twisting by ``rot`` degrees over that
    span.

    Args:
        shape1: 2D shape whose outline is used at height ``0``.
        shape2: 2D shape whose outline is used at height ``height``.
        height: Total height over which the profile transitions from
            ``shape1`` to ``shape2``.
        n: Minimum number of extra angular samples added around the
            profile, besides the vertices already contributed by
            ``shape1`` and ``shape2``.
        rot: Additional rotation, in degrees, applied to ``shape2``'s
            outline relative to ``shape1``'s.

    Returns:
        A function ``f(h)`` returning the list of ``[x, y]`` points of
        the interpolated cross-section at height ``h`` (``0 <= h <=
        height``).

    Example:
        >>> profile = loft(square(10, center=True), circle(r=5), 20)
        >>> linear_extrude(profile, height=20, slices=20).show()
    """
    if height == 0:
        raise ValueError("loft height must be non-zero")
    rot = rot * _math.pi / 180.0
    loft_data = _loft_prepare(shape1, shape2, n, rot)
    return lambda h: _loft_func(loft_data, height, h, rot)


# ---- Design Rule Checks (DRC) ----

def internal(obj: PyOpenSCAD, d: float, angle: float = 120, alpha: float = 90,
             occlusion: bool = True, grow: _typing.Optional[float] = None,
             report: bool = False) -> _typing.Union[PyOpenSCAD, dict]:
    """Minimum wall thickness check between facing surfaces.

    Args:
        obj: Solid to check
        d: Minimum allowed wall thickness
        angle: Minimum angle between face normals (90, 180], default 120
        alpha: Measurement direction control (0-90), default 90
        occlusion: Ignore pairs with connecting line through air, default True
        grow: Lift error solid by this distance, None for automatic
        report: If True, return {"count": n, "min": d or None}

    Returns:
        Error solid showing violations, or report dict if report=True
    """
    return _openscad_core.check(
        obj, "internal",
        distance=d,
        angle_param=angle,
        alpha=alpha,
        occlusion=int(occlusion),
        check_options=None,
        other=None,
        grow=grow,
        report=int(report)
    )


def external(obj: PyOpenSCAD, d: float, other: _typing.Optional[PyOpenSCAD] = None,
             angle: float = 120, alpha: float = 90, occlusion: bool = True,
             grow: _typing.Optional[float] = None, report: bool = False) -> _typing.Union[PyOpenSCAD, dict]:
    """Minimum spacing check between facing surfaces.

    Args:
        obj: Solid to check (gaps inside it or between it and other)
        d: Minimum allowed gap
        other: If given, only check gaps between obj and other
        angle: Minimum angle between face normals (90, 180], default 120
        alpha: Measurement direction control (0-90), default 90
        occlusion: Ignore pairs with connecting line through air, default True
        grow: Lift error solid by this distance, None for automatic
        report: If True, return {"count": n, "min": d or None}

    Returns:
        Error solid showing violations, or report dict if report=True
    """
    return _openscad_core.check(
        obj, "external",
        distance=d,
        angle_param=angle,
        alpha=alpha,
        occlusion=int(occlusion),
        check_options=None,
        other=other,
        grow=grow,
        report=int(report)
    )


def slope(obj: PyOpenSCAD, dir: _typing.Optional[_typing.Sequence[float]] = None,
          min: _typing.Optional[float] = None, max: _typing.Optional[float] = None,
          undercut: bool = False, grow: _typing.Optional[float] = None,
          report: bool = False) -> _typing.Union[PyOpenSCAD, dict]:
    """Face angle check against a direction.

    Args:
        obj: Solid to check
        dir: Reference direction [0,0,1]
        min: Minimum allowed angle in degrees (-90 to 90), default -90
        max: Maximum allowed angle in degrees (-90 to 90), default 90
        undercut: Detect faces hidden along pull direction, default False
        grow: Lift error solid by this distance, None for automatic
        report: If True, return {"count": n, "angle": m, "undercut": k, "worst": angle or None}

    Returns:
        Error solid showing violations, or report dict if report=True
    """
    if dir is None:
        dir = [0, 0, 1]
    if min is None:
        min = -90
    if max is None:
        max = 90
    check_options = {
        "dir": dir,
        "min_deg": min,
        "max_deg": max,
        "parting": 0,
        "parting_pos": 0,
        "undercut": undercut,
        "skip_base": False,
    }
    return _openscad_core.check(
        obj, "slope",
        check_options=check_options,
        other=None,
        grow=grow,
        report=int(report)
    )


def overhang(obj: PyOpenSCAD, angle: float = 45,
             dir: _typing.Optional[_typing.Sequence[float]] = None,
             grow: _typing.Optional[float] = None, report: bool = False) -> _typing.Union[PyOpenSCAD, dict]:
    """Overhang check for 3D printing.

    Args:
        obj: Solid to check
        angle: Maximum allowed overhang from vertical (0-90), default 45
        dir: Build direction [0,0,1]
        grow: Lift error solid by this distance, None for automatic
        report: If True, return {"count": n, "angle": m, "undercut": 0, "worst": angle or None}

    Returns:
        Error solid showing overhangs, or report dict if report=True
    """
    if dir is None:
        dir = [0, 0, 1]
    check_options = {
        "dir": dir,
        "min_deg": -angle,
        "max_deg": 90,
        "parting": 0,
        "parting_pos": 0,
        "undercut": False,
        "skip_base": True,
    }
    return _openscad_core.check(
        obj, "slope",
        check_options=check_options,
        other=None,
        grow=grow,
        report=int(report)
    )


def draft(obj: PyOpenSCAD, angle: float = 2,
          dir: _typing.Optional[_typing.Sequence[float]] = None,
          parting: _typing.Optional[float] = None, undercut: bool = True,
          grow: _typing.Optional[float] = None, report: bool = False) -> _typing.Union[PyOpenSCAD, dict]:
    """Draft angle and undercut check for molding and casting.

    Args:
        obj: Solid to check
        angle: Minimum draft angle in degrees (-90 to 90), default 2
        dir: Pull direction of upper mold half [0,0,1]
        parting: Position of flat parting plane along dir, None for free parting
        undercut: Detect faces hidden along pull direction, default True
        grow: Lift error solid by this distance, None for automatic
        report: If True, return {"count": n, "angle": m, "undercut": k, "worst": angle or None}

    Returns:
        Error solid showing violations, or report dict if report=True
    """
    if dir is None:
        dir = [0, 0, 1]
    parting_mode = 2 if parting is not None else 1  # 1=Free, 2=Plane, 0=None
    parting_pos = parting if parting is not None else 0
    check_options = {
        "dir": dir,
        "min_deg": angle,
        "max_deg": 90,
        "parting": parting_mode,
        "parting_pos": parting_pos,
        "undercut": undercut,
        "skip_base": False,
    }
    return _openscad_core.check(
        obj, "slope",
        check_options=check_options,
        other=None,
        grow=grow,
        report=int(report)
    )


def select(obj: PyOpenSCAD, other: PyOpenSCAD, relation: str = "inside",
           report: bool = False) -> _typing.Union[PyOpenSCAD, dict]:
    """Select the parts of obj by their position relative to other.

    obj is separated into its connected parts; each part is tested
    against other and kept if it matches the relation.

    Args:
        obj: Solid whose parts are selected
        other: Reference solid
        relation: One of:
            "inside" - parts completely inside other
            "not_inside" - parts not completely inside other
            "outside" - parts completely outside other
            "not_outside" - parts touching or reaching into other
            "straddle" - parts crossing the boundary of other
            "not_straddle" - parts completely inside or completely outside
        report: If True, return {"count": n} instead of the selection,
            n being the number of parts that do NOT match

    Returns:
        The selected parts as one object (empty if none matches), or the
        report dict if report=True
    """
    return obj.select(other, relation=relation, report=int(report))
