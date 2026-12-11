# Frames and Construction

PythonSCAD lets you select parts of an object (faces, edges, handles) and
construct new points, lines and planes from them, like in descriptive
geometry ("Darstellende Geometrie"). Two classes carry this:

- **`Frame`**: a 4x4 matrix read as a local coordinate system
- **`FrameList`**: a list of frames, or of objects carrying a frame, with selection methods

Both are subclasses of Python's `list`, so they work everywhere a plain 4x4
matrix or list is accepted.

---

## Frame

A `Frame` is a 4x4 row-major matrix. Columns 0, 1 and 2 are the local X, Y
and Z axes, column 3 is the origin. Handles (such as `obj.origin` after a
transformation), `obj["matrix"]` and all matrices returned by PythonSCAD are
frames.

The same frame can be read in three ways:

| Reading | Uses | Typical source |
|---------|------|----------------|
| **point** | origin | handles, results of `intersect(line=...)` |
| **line** | local X axis through the origin | elements of `edges()` (like `edge()`, which lies on X) |
| **plane** | local XY plane, normal = local Z | elements of `faces()` |

The name of each method or keyword states which reading it uses.

### kind

For construction, a frame can also carry `kind`: `"point"`, `"line"`,
`"plane"` or `None`. Results of `intersect()` and `combine()` have it set,
faces count as `"plane"` and edges as `"line"`. It decides how a frame
passed as positional argument is read, so constructions can be nested:
`a.intersect(b.intersect(c))`.

`kind` is only a hint. A frame that went through a transformation (for
example a handle on a moved object) comes back with `kind` `None`. Then
`intersect()` reads it as a plane and `combine()` as a point, and a keyword
(`plane=`, `line=`, `point=`) makes the reading explicit.

=== "Python"

    ```python
    Frame()                   # identity, kind None
    Frame(m, kind="line")     # from a 4x4 matrix, read as a line
    ```

**Properties and methods:**

| Member | Reading | Description |
|--------|---------|-------------|
| `origin` | point | Origin `[x, y, z]` |
| `x`, `y`, `z` | — | Normalized local axes |
| `normal` | plane | Same as `z` |
| `is_facing(d, tol_deg=1)` | plane | Normal deviates at most `tol_deg` degrees from direction `d` |
| `is_parallel(d, tol_deg=1)` | line | X axis parallel or antiparallel to `d` |
| `height(d)` | point | Position of the origin along direction `d` |
| `z_along_x()` | line | Same frame rotated so that local Z points along the line, to place Z-oriented objects (cylinder, extrusions) along it |
| `kind` | — | `"point"`, `"line"`, `"plane"` or `None`, see above |
| `intersect(...)` | plane | Construction, see below |
| `combine(...)` | point | Construction, see below |

**Example:**

=== "Python"

    ```python
    from pythonscad import *

    top = cube(10).faces().facing([0, 0, 1])[0]
    print(top.normal)             # [0.0, 0.0, 1.0]
    print(top["matrix"].origin)   # [5.0, 5.0, 10.0]
    ```

### Frame members on faces and edges

Faces from `faces()` and edges from `edges()` offer `intersect`, `combine`,
`normal`, `height`, `is_facing`, `is_parallel`, `z_along_x` and `kind`
directly; they are forwarded to their frame `obj["matrix"]`. A face is read
as a plane, an edge as a line. Handles with the same name take precedence;
other objects raise `AttributeError`.

---

## FrameList

`faces()` and `edges()` return a `FrameList`. Its elements can be frames,
4x4 lists, or objects with a `["matrix"]` (faces and edges). The selection
methods only look at the frames of the elements, so they work for faces,
edges and lists of handles alike.

| Method | Uses | Returns | Description |
|--------|------|---------|-------------|
| `facing(d, tol_deg=1)` | Z | FrameList | Elements whose normal points in direction `d` |
| `parallel(d, tol_deg=1)` | X | FrameList | Elements whose direction is parallel to `d` (either sign) |
| `sort_along(d)` | origin | FrameList | Sorted by position along `d`, lowest first |
| `max_along(d)` | origin | element | The element lying furthest in direction `d` |
| `where(pred)` | any | FrameList | Elements for which `pred(element)` is true |
| `neighbors(face)` | adjacency | FrameList | Faces sharing an edge with `face` |

Filters return a new `FrameList`, slices do too. `max_along()` on an empty
list raises `ValueError`.

`neighbors()` uses the `["face_id"]` and `["neighbors"]` entries that
`faces()` stores on every face. It also works on filtered lists, where it
returns only the neighbors still in the list, and on transformed faces.

**Examples:**

=== "Python"

    ```python
    from pythonscad import *

    body = cube(10) | cube(4).up(10)
    faces = body.faces()

    # highest face pointing up: top of the small cube
    top = faces.facing([0, 0, 1]).max_along([0, 0, 1])

    # without facing(), a slanted face could win instead
    upper = faces.sort_along([0, 0, 1])[-3:]

    # faces next to the top face
    sides = faces.neighbors(top)

    # anything else with a predicate
    low = faces.where(lambda f: f.height([0, 0, 1]) < 5)

    # edges of a 2D outline along X
    along_x = square(10).edges().parallel([1, 0, 0])
    ```

---

## Construction: intersect and combine

Points, lines and planes can be intersected and combined. Both `self` and
the argument are read by their [kind](#kind); without kind, `intersect()`
reads a frame as a plane and `combine()` as a point. A keyword forces the
reading of the argument. Arguments may be frames, 4x4 lists or faces/edges.

| Call | Result |
|------|--------|
| `plane.intersect(plane2)` | line |
| `plane.intersect(line)`, `line.intersect(plane)` | point |
| `plane.intersect(plane2, plane2=plane3)` | point (three planes) |
| `point.combine(point2)` | line |
| `point.combine(line)`, `line.combine(point)` | plane |
| `point.combine(q, point2=r)` | plane (three points) |

Keyword forms: `intersect(plane=...)`, `intersect(line=...)`,
`combine(point=...)`, `combine(line=...)`. Other combinations (two lines,
a point in `intersect()`, a plane in `combine()`) raise `TypeError`.

Results keep as much orientation as possible (`E` is the plane, `P` the
point, regardless of which side of the call they are on):

| Construction | Origin | X | Z |
|--------------|--------|---|---|
| plane `E` ∩ plane | point of the line closest to the world origin | line direction | normal of `E` (`self`) |
| plane `E` ∩ line | intersection point | from `E` | normal of `E` |
| three planes `E`, ... | intersection point | from `E` (`self`) | normal of `E` |
| point `P` + point `q` | `P` (`self`) | towards `q` | world Z made perpendicular to X; world Y if X is within about 26° of Z |
| point `P` + line `l` | foot of the perpendicular from `P` to `l` | line direction | X × (towards `P`) |
| point `P` + `q` + `r` | `P` (`self`) | towards `q` | (q − P) × (r − P) |

So a point cut out of a face lies on it with the face's orientation and can
be used as a handle directly.

Degenerate input (parallel planes, a line parallel to the plane, coincident
or collinear points, a point on the line) raises `ValueError`. The
tolerance is `pythonscad._frame.EPS`.

**Examples:**

=== "Python"

    ```python
    from pythonscad import *

    faces = cube(10).faces()
    top   = faces.facing([0, 0, 1])[0]
    right = faces.facing([1, 0, 0])[0]
    back  = faces.facing([0, 1, 0])[0]

    edge   = top.intersect(right)                 # line along the top right edge
    corner = back.intersect(edge)                 # point [10, 10, 10]
    same   = top.intersect(right, plane2=back)    # the same point

    # a cylinder along the edge
    rod = cylinder(r=1, h=12, center=True).multmatrix(edge.z_along_x())

    # plane through the world origin and the edge
    cut = Frame().combine(edge)
    ```

---

## hull with points and faces

`hull()` accepts points next to objects: an `[x, y, z]` vector, a `Frame`
(its origin) or a list of them. Faces from `faces()` contribute their
corners where they lie in space. See [hull](booleans.md#hull).

**Example: stellated octahedron**

Each spike sits on a face of an octahedron. Its tip is where the planes of
the three neighboring faces meet: the line where two of them meet, cut with
the third.

=== "Python"

    ```python
    from pythonscad import *

    r = 10
    octa = hull([r, 0, 0], [-r, 0, 0], [0, r, 0], [0, -r, 0], [0, 0, r], [0, 0, -r])

    faces = octa.faces()
    spikes = []
    for f in faces:
        a, b, c = faces.neighbors(f)
        spikes.append(hull(f, a.intersect(b.intersect(c))))

    union(octa, *spikes).show()
    ```

The same works for the icosahedron. For a cube the neighboring faces are
parallel in pairs, so `intersect()` raises `ValueError`: a cube cannot be
stellated.

This construction needs a regular solid. On a subdivided sphere such as
`sphere(3, style="octa")` the faces are not all alike, so the planes of the
neighbors meet off-center. `sphere(3, style="octa", fn=4)` is the plain
octahedron.

**Example: centered spikes**

For spikes centered on any face, put the tip on the normal through the
face's origin, which is its area centroid:

=== "Python"

    ```python
    from pythonscad import *

    s = sphere(10, style="octa")
    spikes = []
    for f in s.faces():
        c, n = f["matrix"].origin, f.normal
        spikes.append(hull(f, [c[i] + 2 * n[i] for i in range(3)]))

    union(s, *spikes).show()
    ```
