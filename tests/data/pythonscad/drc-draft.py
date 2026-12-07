import math

from pythonscad import *

# draft(): demoldability of a cast part, pull direction +z, 2 degrees.
# Body with 5 degree taper passes; the vertical square boss lacks draft
# and the groove around the body is an undercut.

fn = 48
taper = cylinder(h=12, r1=10, r2=10 - 12 * math.tan(math.radians(5)))
groove = cylinder(r=12, h=1.5).up(4) - cylinder(r=8.6, h=1.5).up(4)
boss = cube([5, 5, 6], center=True).up(15)
part = taper - groove | boss

show([part, draft(part, 2).color("red")])
