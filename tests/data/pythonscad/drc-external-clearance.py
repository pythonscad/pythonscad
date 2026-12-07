from pythonscad import *

# external(other=...): clearance between a plate and two pins
# (print-in-place joints need at least 0.4 mm).
# Left pin: 0.2 mm gap -> red ring. Right pin: 0.6 mm gap -> clean.

fn = 48
plate = cube([30, 16, 4])
plate -= cylinder(r=3.2, h=6).translate([8, 8, -1])
plate -= cylinder(r=3.6, h=6).translate([22, 8, -1])
pins = cylinder(r=3, h=7).translate([8, 8, -1.5]) | cylinder(r=3, h=7).translate([22, 8, -1.5])

err = external(plate, 0.4, other=pins)
show([plate, pins.color("lightblue"), err.color("red")])
