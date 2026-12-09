from pythonscad import *

# internal(): thin glass of a plano-concave lens blank.
# The spherical dimple leaves less than 1.5 mm in the middle; the
# error solid is one lens-shaped piece. The part is cut open at x = 0,
# so the red error solid shows in the removed half.

fn = 40
part = cube([20, 2, 20], center=True) - sphere(r=5).front(4)
err = internal(part, 1.5)

keep = cube([30, 30, 30], center=True).left(15)
show([part & keep, err.color("red")])
