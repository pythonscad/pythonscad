#!/usr/bin/env python3
"""Tests for animate() with the command line option --animate.

Usage:
    test_python_animate.py <path-to-pythonscad>
"""
from __future__ import annotations

import re
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

TIMEOUT_SECONDS = 120
BINARY = ""


class AnimateTest(unittest.TestCase):
    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory(prefix="pythonscad-animate-")
        self.addCleanup(self._tmp.cleanup)
        self.dir = Path(self._tmp.name)

    def run_script(self, script: str, *args: str, suffix: str = "csg") -> subprocess.CompletedProcess:
        path = self.dir / "model.py"
        path.write_text("from pythonscad import *\n" + script, encoding="utf-8")
        result = subprocess.run(
            [BINARY, "--trust-python", *args, "-o", str(self.dir / f"f.{suffix}"), str(path)],
            capture_output=True, text=True, timeout=TIMEOUT_SECONDS, check=False,
        )
        # The console wrapper on Windows (pythonscad.com) sends stderr to stdout
        result.output = result.stdout + result.stderr
        return result

    def frames(self) -> dict[int, str]:
        return {int(p.stem[1:]): p.read_text() for p in sorted(self.dir.glob("f[0-9]*.csg"))}

    def offsets(self) -> dict[int, list[float]]:
        """x of each multmatrix() in each frame"""
        return {
            k: [float(x) for x in re.findall(r"multmatrix\(\[\[[^\]]*?, ([^,\]]+)\]", text)]
            for k, text in self.frames().items()
        }

    def test_state_and_single_run(self) -> None:
        r = self.run_script(
            "print('script runs')\n"
            "def sim():\n"
            "    x, v = 1, 1\n"
            "    while True:\n"
            "        yield cube(1).right(x)\n"
            "        x, v = x + v, x\n"
            "animate(sim())\n", "--animate", "6")
        self.assertEqual(r.returncode, 0, r.output)
        self.assertEqual(self.offsets(), {0: [1], 1: [2], 2: [3], 3: [5], 4: [8], 5: [13]})
        self.assertEqual(r.output.count("script runs"), 1, r.output)

    def test_part_built_in_advance_keeps_its_shape(self) -> None:
        # Nodes of later frames must not get the index of a node which the
        # script created before, or the geometry cache mixes them up. The many
        # spheres make sure that a counter which starts again hits that index.
        r = self.run_script(
            "parts = [cube([20, 1, 20 + i]) for i in range(4)]\n"
            "def sim():\n"
            "    for part in parts:\n"
            "        yield [sphere(1, fn=8) for _ in range(100)] + [part]\n"
            "animate(sim())\n", "--animate", "4", suffix="stl")
        self.assertEqual(r.returncode, 0, r.output)
        for i in range(4):
            stl = (self.dir / f"f{i:05d}.stl").read_text()
            z = [float(v.split()[3]) for v in stl.splitlines() if v.strip().startswith("vertex")]
            self.assertAlmostEqual(max(z), 20 + i, places=4)

    def test_scenery(self) -> None:
        r = self.run_script(
            "show(cylinder(r=3, h=1))\n"
            "animate(cube(1).right(i + 1) for i in range(3))\n", "--animate", "3")
        self.assertEqual(r.returncode, 0, r.output)
        self.assertEqual(self.offsets(), {0: [1], 1: [2], 2: [3]})
        for text in self.frames().values():
            self.assertEqual(text.count("cylinder("), 1, text)

    def test_show_inside_generator(self) -> None:
        r = self.run_script(
            "def sim():\n"
            "    for i in range(1, 3):\n"
            "        show(cube(i))\n"
            "        yield\n"
            "animate(sim())\n", "--animate", "2")
        self.assertEqual(r.returncode, 0, r.output)
        self.assertEqual([t.count("cube(") for t in self.frames().values()], [1, 1])

    def test_generator_ends(self) -> None:
        r = self.run_script("animate(cube(i + 1) for i in range(3))\n", "--animate", "10")
        self.assertEqual(r.returncode, 0, r.output)
        self.assertEqual(sorted(self.frames()), [0, 1, 2])
        self.assertIn("ended after 3 frames", r.output)

    def test_frames_closes_generator(self) -> None:
        r = self.run_script(
            "def sim():\n"
            "    try:\n"
            "        while True: yield cube(1)\n"
            "    finally:\n"
            "        print('closed')\n"
            "animate(sim(), frames=4)\n", "--animate", "10")
        self.assertEqual(r.returncode, 0, r.output)
        self.assertEqual(sorted(self.frames()), [0, 1, 2, 3])
        self.assertIn("closed", r.output)

    def test_sharding(self) -> None:
        script = "animate(cube(1).right(i + 1) for i in range(6))\n"
        r = self.run_script(script, "--animate", "6", "--animate-sharding", "2/3")
        self.assertEqual(r.returncode, 0, r.output)
        self.assertEqual(self.offsets(), {2: [3], 3: [4]})

    def test_exception(self) -> None:
        r = self.run_script(
            "def sim():\n"
            "    yield cube(1)\n"
            "    raise ValueError('broken')\n"
            "animate(sim())\n", "--animate", "5")
        self.assertEqual(r.returncode, 1, r.output)
        self.assertEqual(sorted(self.frames()), [0])
        self.assertIn("broken", r.output)

    def test_first_frame_without_animate_option(self) -> None:
        r = self.run_script("animate(cube(1).right(i + 1) for i in range(3))\n")
        self.assertEqual(r.returncode, 0, r.output)
        self.assertIn("[1, 0, 0, 1]", (self.dir / "f.csg").read_text())

    def test_no_keys_without_gui(self) -> None:
        r = self.run_script(
            "def sim():\n"
            "    yield cube(1)\n"
            "    print('keys:', keys() == frozenset())\n"
            "    yield cube(2)\n"
            "animate(sim())\n", "--animate", "2")
        self.assertEqual(r.returncode, 0, r.output)
        self.assertIn("keys: True", r.output)

    def test_time_variable_still_works(self) -> None:
        r = self.run_script("cube(1).right(1 + t).show()\n", "--animate", "4")
        self.assertEqual(r.returncode, 0, r.output)
        self.assertEqual(self.offsets(), {0: [1], 1: [1.25], 2: [1.5], 3: [1.75]})

    def test_arguments(self) -> None:
        r = self.run_script(
            "def sim(): yield cube(1)\n"
            "for call in (lambda: animate(sim), lambda: animate(cube(1)), lambda: animate(5),\n"
            "             lambda: animate(sim(), fps=0), lambda: animate(sim(), frames=0)):\n"
            "    try: call()\n"
            "    except (TypeError, ValueError) as e: print('refused:', e)\n"
            "cube(1).show()\n")
        self.assertEqual(r.returncode, 0, r.output)
        self.assertEqual(r.output.count("refused:"), 5, r.output)
        self.assertIn("animate(f())", r.output)


if __name__ == "__main__":
    if len(sys.argv) < 2 or not Path(sys.argv[1]).is_file():
        print("usage: test_python_animate.py <pythonscad-binary>", file=sys.stderr)
        sys.exit(2)
    BINARY = str(Path(sys.argv.pop(1)).resolve())
    unittest.main()
