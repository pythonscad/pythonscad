# Boolean Operations

Boolean operations combine multiple solids using constructive solid geometry (CSG).

**PythonSCAD boolean fillets (`r`, `fn`):** On `union`, `difference`, and `intersection`, optional `r` / `fn` round only the **boolean seam** corners (edges created where operands meet). This works for 3D solids (Manifold backend) and 2D outlines (Clipper). Pre-existing corners that are not on a seam are left sharp — unlike `offset(r=...)`, which rounds every corner.

## union

Combine multiple objects into one. The result contains all volume from all inputs.

**Syntax:**

=== "Python"

    ```python
    union(obj1, obj2, ..., r=None, fn=None)
    obj1 | obj2
    ```

**Parameters:**

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `obj1, obj2, ...` | solids | — | Objects to combine |
| `r` | float | — | Fillet radius for boolean seam edges (PythonSCAD extension) |
| `fn` | int | — | Number of segments for fillet rounding (PythonSCAD extension) |

**Examples:**

=== "Python"

    ```python
    from pythonscad import *

    union(cube(10), sphere(7)).show()

    # Operator form
    (cube(10) | sphere(7)).show()

    # Filleted seams (3D)
    union(cube(10), sphere(7).right(5), r=1, fn=10).show()

    # Filleted seams (2D)
    union(square(10, center=True), square(10, center=True).rotz(45), r=1.4, fn=8).show()
    ```

**OpenSCAD reference:** [union](https://en.wikibooks.org/wiki/OpenSCAD_User_Manual/CSG_Modelling#union)

---

## difference

Subtract one or more objects from the first object.

**Syntax:**

=== "Python"

    ```python
    difference(obj1, obj2, ..., r=None, fn=None)
    obj1 - obj2
    ```

**Parameters:**

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `obj1` | solid | — | Base object |
| `obj2, ...` | solids | — | Objects to subtract |
| `r` | float | — | Fillet radius for boolean seam edges (PythonSCAD extension) |
| `fn` | int | — | Number of segments for fillet rounding (PythonSCAD extension) |

**Examples:**

=== "Python"

    ```python
    from pythonscad import *

    difference(cube(10), sphere(7)).show()

    # Operator form
    (cube(10) - sphere(7)).show()

    # Filleted seams (3D)
    difference(cube(10), cylinder(r=4, h=12, center=True), r=0.5, fn=8).show()

    # Filleted seams (2D)
    difference(square(10, center=True), square(10, center=True).rotz(45).back(10), r=1.4, fn=8).show()
    ```

**OpenSCAD reference:** [difference](https://en.wikibooks.org/wiki/OpenSCAD_User_Manual/CSG_Modelling#difference)

---

## intersection

Keep only the volume that is common to all input objects.

**Syntax:**

=== "Python"

    ```python
    intersection(obj1, obj2, ..., r=None, fn=None)
    obj1 & obj2
    ```

**Parameters:**

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `obj1, obj2, ...` | solids | — | Objects to intersect |
| `r` | float | — | Fillet radius for boolean seam edges (PythonSCAD extension) |
| `fn` | int | — | Number of segments for fillet rounding (PythonSCAD extension) |

**Examples:**

=== "Python"

    ```python
    from pythonscad import *

    intersection(cube(10), sphere(7)).show()

    # Operator form
    (cube(10) & sphere(7)).show()

    # Filleted seams (2D)
    intersection(square(10, center=True), square(10, center=True).rotz(45), r=1.4, fn=8).show()
    ```

**OpenSCAD reference:** [intersection](https://en.wikibooks.org/wiki/OpenSCAD_User_Manual/CSG_Modelling#intersection)

---

## hull

Create the convex hull of objects and points. The result is the smallest convex solid that contains all inputs.

**Syntax:**

=== "Python"

    ```python
    hull(obj1, obj2, ..., point1, point2, ...)
    obj1 ^ obj2
    ```

**Parameters:**

| Parameter | Type | Description |
|-----------|------|-------------|
| `obj1, obj2, ...` | solids or lists of solids | Objects to hull |
| `point1, point2, ...` | `[x, y, z]`, [Frame](frames.md#frame), or lists of them | Points to include; a Frame contributes its origin |

Arguments can be mixed in any order.

**2D and 3D:** The hull is computed in 3D when points are given, when a 2D
object is placed in 3D (such as a face from [faces](properties.md#faces)),
or when 2D and 3D objects are mixed. 2D objects then contribute their
corners where they lie in space. Only 2D objects in the XY plane, without
points, give a 2D hull as before. 1D objects are ignored with a warning.

**Examples:**

=== "Python"

    ```python
    from pythonscad import *

    hull(cube(3), sphere(2).right(10)).show()

    # Operator form
    (cube(3) ^ sphere(2).right(10)).show()

    # Points only: a tetrahedron
    hull([0, 0, 0], [10, 0, 0], [0, 10, 0], [0, 0, 10]).show()

    # A pyramid on a square
    hull(square(10, center=True), [0, 0, 8]).show()

    # A spike on the top face of a cube
    c = cube(10)
    top = c.faces().facing([0, 0, 1])[0]
    (c | hull(top, [5, 5, 18])).show()
    ```

See [Frames and Construction](frames.md) for constructing points from faces.

**OpenSCAD reference:** [hull](https://en.wikibooks.org/wiki/OpenSCAD_User_Manual/Transformations#hull)

---

## fill

Fill concavities in a 2D shape, creating a convex outline.

**Syntax:**

=== "Python"

    ```python
    fill(obj1, obj2, ...)
    ```

**Parameters:**

| Parameter | Type | Description |
|-----------|------|-------------|
| `obj1, obj2, ...` | 2D solids | Shapes to fill |

**Examples:**

=== "Python"

    ```python
    from pythonscad import *

    fill(polygon([[0,0], [10,0], [5,3], [10,10], [0,10]])).show()
    ```

---

## minkowski

Compute the Minkowski sum of two objects. Conceptually, this "traces" one object around the surface of the other, useful for rounding edges.

**Syntax:**

=== "Python"

    ```python
    minkowski(obj1, obj2, convexity=2)
    obj1 % obj2
    ```

**Parameters:**

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `obj1` | solid | — | Base object |
| `obj2` | solid | — | Object to trace around `obj1` |
| `convexity` | int | `2` | Convexity for rendering |

**Examples:**

=== "Python"

    ```python
    from pythonscad import *

    # Round the edges of a cube
    minkowski(cube(10), sphere(1)).show()

    # Operator form
    (cube(10) % sphere(1)).show()
    ```

**OpenSCAD reference:** [minkowski](https://en.wikibooks.org/wiki/OpenSCAD_User_Manual/Transformations#minkowski)

---

## concat

Concatenate the meshes of multiple objects without performing boolean operations. This is useful when sub-parts are not yet watertight and CSG would fail.

**Syntax:**

=== "Python"

    ```python
    concat(obj1, obj2, ...)
    ```

**Parameters:**

| Parameter | Type | Description |
|-----------|------|-------------|
| `obj1, obj2, ...` | solids or lists | Objects to concatenate |

**Examples:**

=== "Python"

    ```python
    from pythonscad import *

    alltogether = concat(part1, part2, part3)
    alltogether.show()
    ```
