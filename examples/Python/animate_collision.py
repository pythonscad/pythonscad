"""Two pucks on an air table, bouncing off each other and off the border.

Each frame continues from the state of the one before, which is not possible
with the time variable t. Press F5, the animation panel opens by itself.
"""
from pythonscad import *

SIZE = 100
RADIUS = 8
DT = 0.04


def bounce(a, b):
    # elastic collision of two bodies with the same mass
    n = [b["pos"][i] - a["pos"][i] for i in range(2)]
    dist = (n[0] ** 2 + n[1] ** 2) ** 0.5
    if dist == 0 or dist > 2 * RADIUS:
        return
    n = [c / dist for c in n]
    v = sum((a["vel"][i] - b["vel"][i]) * n[i] for i in range(2))
    if v <= 0:
        return  # already moving apart
    for i in range(2):
        a["vel"][i] -= v * n[i]
        b["vel"][i] += v * n[i]


def simulation():
    puck = cylinder(r=RADIUS, h=5) - cylinder(r=3, h=5).up(3)  # built only once
    pucks = [
        {"pos": [20, 30], "vel": [70, 45], "color": "orange"},
        {"pos": [70, 60], "vel": [-30, 20], "color": "steelblue"},
    ]
    while True:
        yield [puck.translate(p["pos"] + [0]).color(p["color"]) for p in pucks]
        for p in pucks:
            for i in range(2):
                p["pos"][i] += p["vel"][i] * DT
                low, high = RADIUS, SIZE - RADIUS
                if not low <= p["pos"][i] <= high:
                    p["pos"][i] = min(max(p["pos"][i], low), high)
                    p["vel"][i] *= -1
        bounce(*pucks)


# shown in all frames
show(cube([SIZE, SIZE, 2]).down(2).color("lightgray"))

animate(simulation(), fps=25)
