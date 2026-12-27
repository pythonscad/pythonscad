"""Echo test for PostScript export: 2D gives printable pages, 3D foldable sheets."""

import os
import re
import tempfile

from openscad import cube, export, square


def expect(label, fn, exc):
    try:
        fn()
    except exc as e:
        print(f"{label}: {type(e).__name__}: {e}")
    else:
        print(f"{label}: NO EXCEPTION (expected {exc.__name__})")


def read(filename):
    with open(filename, encoding="latin-1") as f:
        return f.read()


flat = square([100, 20])
empty = square(5) - square(10)

with tempfile.TemporaryDirectory() as tmp:
    ps = os.path.join(tmp, "out.ps")

    # 2D: one page per entry, on the smallest paper which holds the drawing.
    export([flat, empty, square([210, 297]), square([300, 200]), square([2000, 10])], ps)
    data = read(ps)
    print("media:", re.findall(r"%%PageMedia: (\S+)", data))
    print("sizes:", re.findall(r"%%PageBoundingBox: 0 0 (\d+ \d+)", data))

    # 3D: the model is unfolded, each entry on its own sheets.
    export(cube(20), ps)
    one = read(ps)
    print("foldable:", one.startswith("%!PS-Adobe"), "dashed" if "[2.5 2] 0 setdash" in one else "")
    export([cube(20), cube(20)], ps)
    print("two objects:", read(ps).count("showpage") == 2 * one.count("showpage"))

    # Checked before the file is opened.
    os.remove(ps)
    expect("mixed", lambda: export([flat, cube(5)], ps), TypeError)
    print("leftover:", os.listdir(tmp))
