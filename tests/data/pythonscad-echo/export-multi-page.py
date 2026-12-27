"""Echo test for multi-page ``export()``: one PDF/SVG page per list entry.

PDF bytes depend on the cairo version, so this checks the page count and the
page sizes instead of comparing against a golden file.
"""

import os
import re
import tempfile
import zlib

from openscad import circle, cube, export, osimport, square


def expect(label, fn, exc):
    try:
        fn()
    except exc as e:
        print(f"{label}: {type(e).__name__}: {e}")
    except Exception as e:
        print(f"{label}: UNEXPECTED {type(e).__name__}: {e}")
    else:
        print(f"{label}: NO EXCEPTION (expected {exc.__name__})")


def bounds(obj):
    pts = [p for outline in obj.mesh() for p in outline]
    size = [max(p[i] for p in pts) - min(p[i] for p in pts) for i in (0, 1)]
    return [round(s, 3) for s in size]


def page_sizes(filename):
    with open(filename, "rb") as f:
        data = f.read()
    # Newer cairo versions write the page objects into compressed streams.
    for stream in re.findall(rb"stream\r?\n(.*?)\r?\nendstream", data, re.S):
        try:
            data += zlib.decompress(stream)
        except zlib.error:
            pass
    boxes = re.findall(rb"/MediaBox \[ 0 0 (\d+) (\d+) \]", data)
    return [(int(w), int(h)) for w, h in boxes]


wide = square([100, 20])
tall = square([20, 100])
disc = circle(r=10, fn=16)
empty = square(5) - square(10)

with tempfile.TemporaryDirectory() as tmp:
    pdf = os.path.join(tmp, "pages.pdf")
    svg = os.path.join(tmp, "pages.svg")

    # One page per entry.
    export([wide, tall, disc], pdf)
    print("pdf pages:", page_sizes(pdf))

    # A single page can be read back by its number.
    export([wide, tall], svg)
    print("svg page1:", bounds(osimport(svg, layer="page1")))
    print("svg page2:", bounds(osimport(svg, layer="page2")))

    # Empty entries are skipped, they have no extent to make a page from.
    export([wide, empty, tall], svg)
    with open(svg, encoding="utf-8") as f:
        print("svg pages:", re.findall(r'<inkscape:page id="([^"]*)"', f.read()))

    # Errors are raised before the file is opened.
    os.remove(svg)
    expect("3D in svg", lambda: export([wide, cube(5)], svg), TypeError)
    expect("all empty", lambda: export([empty, empty], svg), ValueError)
    expect("not an object", lambda: export([wide, 42], pdf + "2.pdf"), TypeError)
    # The dict form names the parts of a 3MF file, it does not make pages.
    expect("dict", lambda: export({"a": wide, "b": tall}, svg), TypeError)
    print("leftover:", sorted(os.listdir(tmp)))
