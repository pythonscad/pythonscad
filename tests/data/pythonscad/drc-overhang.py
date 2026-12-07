from pythonscad import *

# overhang(): 3D printing without support (45 degrees).
# Bridge with a round arch and a mushroom cap: the top of the arch and
# the underside of the cap overhang; the 45 degree chamfer passes.

fn = 48
bridge = cube([30, 8, 12]) - cylinder(r=7, h=10).rotx(-90).translate([15, -1, 0])
cap = cylinder(r=2, h=6) | cylinder(r=5, h=2).up(6)
chamfer = cylinder(r1=2, r2=5, h=3)
part = bridge | cap.translate([40, 4, 0]) | (chamfer | cylinder(r=5, h=2).up(3)).translate([54, 4, 0])

show([part, overhang(part, 45).color("red")])
