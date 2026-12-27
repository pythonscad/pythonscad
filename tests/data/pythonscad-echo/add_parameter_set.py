"""Regression: -p/-P must reach add_parameter() and the Customizer class.

Run with add_parameter_set.json (see tests/CMakeLists.txt). Covers every
parameter type, clamping to the declared range, values that do not fit and
therefore keep the default, and names that are missing on either side.
"""

from pythonscad import *

width = add_parameter("width", 60, range=range(20, 151), description="Outer width", group="Size")
wall = add_parameter("wall", 2.0, range=(0.5, 5.0, 0.5))
holes = add_parameter("holes", True)
title = add_parameter("title", "abc", max_length=5)
quality = add_parameter("quality", 5, options={3: "Low", 5: "Medium", 8: "High"})
tint = add_parameter("tint", "red", options=["red", "blue"])
size = add_parameter("size", [1, 2, 3], range=(0, 9, 1))
wrong_number = add_parameter("wrong_number", 1)
wrong_option = add_parameter("wrong_option", "a", options=["a", "b"])
not_in_set = add_parameter("not_in_set", 42)
hidden = add_parameter("hidden", 7, group="Hidden")

params = Customizer()
params.group("Container").add_parameter("depth", 4)

for value in (width, wall, holes, title, quality, tint, size, wrong_number, wrong_option, not_in_set, hidden,
              params["depth"]):
    print(type(value).__name__, repr(value))

# The WASM smoke test checks the geometry, because print() output can be lost
# there when stdout is a pipe.
cube([width, size[1], size[2]]).show()
