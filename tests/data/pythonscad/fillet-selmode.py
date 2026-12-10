from openscad import *

# The mask covers only the middle of the top front edge, not its corners.
fig = cube(10, center=True)
mask = cube([2, 2, 2], center=True) + [0, -5, 5]

# selmode="edges" (default): the edge midpoint lies in the mask -> rounded
fig.fillet(3, mask, fn=12).show()

# selmode="corners": neither corner lies in the mask -> nothing is rounded
fig.fillet(3, mask, fn=12, selmode="corners").right(15).show()

# A mask covering one whole face selects that face's four edges in both modes
face = cube([30, 1, 30], center=True) + [0, -5, 0]
fig.fillet(2, face, fn=12).right(30).show()
fig.fillet(2, face, fn=12, selmode="corners").right(45).show()
