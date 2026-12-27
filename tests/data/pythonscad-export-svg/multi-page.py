"""Regression fixture for the list form of ``export()`` with SVG output.

Every list entry becomes a page: an ``<inkscape:page>`` element plus a layer
named page1, page2, ... The objects differ in size and position on purpose,
so that the golden shows the pages lined up without overlapping. The last
entry is a list itself, whose objects share one page.
"""
from pythonscad import circle, export, square

plate = square([30, 20])
disc = circle(r=5, fn=8).translate([100, -50]).color("red")
strip = square([10, 40], center=True)

export([plate, disc, [strip, square([20, 5])]], "multi-page.svg")

# A list with a single entry stays a plain SVG without any page markup.
export([plate], "single-entry.svg")
