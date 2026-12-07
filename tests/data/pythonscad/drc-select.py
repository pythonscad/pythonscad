from pythonscad import *

# select(): keep-out zone around a mounting hole of a PCB.
# select() returns the parts that match the relation: "outside" keeps
# the components clear of the zone (blue), "not_outside" the ones
# reaching into it (red). The zone is drawn as a green disk.

fn = 32
board = cube([40, 30, 1.6]) - cylinder(r=1.6, h=4).translate([6, 6, -1])
zone = cylinder(r=6, h=6).translate([6, 6, 0])

parts = cube([6, 4, 2]).translate([10, 3, 1.6])       # reaches into the zone
parts |= cube([4, 4, 3]).translate([3, 10, 1.6])      # reaches into the zone
parts |= cube([8, 6, 2]).translate([20, 4, 1.6])      # clear
parts |= cylinder(r=3, h=5).translate([30, 20, 1.6])  # clear
parts |= cube([10, 3, 1]).translate([14, 22, 1.6])    # clear

show([board, select(parts, zone, "outside").color("lightblue"),
      select(parts, zone, "not_outside").color("red"),
      (zone - board).intersection(cube([50, 50, 0.05]).up(1.6)).color("green")])
