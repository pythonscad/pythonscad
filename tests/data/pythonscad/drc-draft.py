import math

from pythonscad import *

# draft(): demoldability of a cast part, pull direction +z, 2 degrees.
# The body with 5 degree taper passes; the vertical square boss lacks
# draft and the groove around the body is an undercut (the red ring is
# the sand trapped in it). The error solid is shown beside the part,
# without grow: flat, axis-aligned faces keep the result identical on
# all platforms (a round groove falls apart into slivers differently).

s = 1 - 2 * 12 * math.tan(math.radians(5)) / 20
body = square([20, 20], center=True).linear_extrude(height=12, scale=[s, s])
groove = cube([24, 24, 1.5], center=True).up(4.75) - cube([16.6, 16.6, 1.5], center=True).up(4.75)
boss = cube([5, 5, 6], center=True).up(15)
part = body - groove | boss

show([part, draft(part, 2, grow=0).color("red").right(26)])
