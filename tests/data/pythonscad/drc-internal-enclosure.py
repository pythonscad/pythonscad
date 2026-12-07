from pythonscad import *

# internal(): printability of an open enclosure (minimum wall 1.2 mm).
# Too thin: the 0.8 mm floor, the 0.6 mm wall of the screw boss and the
# 0.8 mm rib. The 2 mm side walls pass.

fn = 32
shell = cube([40, 30, 12]) - cube([36, 26, 12]).translate([2, 2, 0.8])
boss = cylinder(r=3, h=9).translate([9, 15, 0]) - cylinder(r=2.4, h=10).translate([9, 15, 0.8])
rib = cube([0.8, 26, 6]).translate([26, 2, 0])
part = shell | boss | rib

show([part, internal(part, 1.2).color("red")])
