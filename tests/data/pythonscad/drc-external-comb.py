from pythonscad import *

# external(): narrow slots inside one part (e.g. a cooling grille).
# Slots 0.3, 0.6, 1.0 and 1.5 mm wide, limit 0.8 mm: the two narrow
# slots fill with red, the wide ones stay clean.

comb = cube([20, 10, 3])
x = 2
for w in [0.3, 0.6, 1.0, 1.5]:
    comb -= cube([w, 8, 4]).translate([x, 2, -0.5])
    x += w + 3

show([comb, external(comb, 0.8).color("red")])
