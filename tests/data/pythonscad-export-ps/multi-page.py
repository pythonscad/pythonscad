"""Regression fixture for ``export()`` of 2D objects to PostScript.

Every list entry becomes a page. The entries cover both orientations, a
drawing which needs A3, holes, object colors and a nested list whose objects
share one page.
"""
from pythonscad import circle, export, square

plate = square([100, 60]) - square([20, 20]).translate([10, 10])
tall = square([20, 100]).color("red")
large = square([400, 200])

export([plate, [tall, circle(r=5, fn=8)], large], "multi-page.ps")

# A single object gives a document with one page.
export(plate, "single.ps")
