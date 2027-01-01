"""Two pucks on an air table, bouncing off each other and off the border.

Each frame continues from the state of the one before, which is not possible
with the time variable t. Press F5, the animation panel opens by itself.
"""
from pythonscad import *

TABLE_SIZE = 100
RADIUS = 8
FPS = 25


class Puck:
    def __init__(self, x, y, speed_x, speed_y, color):
        self.x = x
        self.y = y
        self.speed_x = speed_x  # mm per second
        self.speed_y = speed_y
        self.color = color

    def move(self):
        self.x += self.speed_x / FPS
        self.y += self.speed_y / FPS

    def bounce_off_border(self):
        low = RADIUS
        high = TABLE_SIZE - RADIUS

        if self.x < low:
            self.x = low
            self.speed_x = abs(self.speed_x)
        if self.x > high:
            self.x = high
            self.speed_x = -abs(self.speed_x)

        if self.y < low:
            self.y = low
            self.speed_y = abs(self.speed_y)
        if self.y > high:
            self.y = high
            self.speed_y = -abs(self.speed_y)

    def solid(self, shape):
        return shape.translate([self.x, self.y, 0]).color(self.color)


def bounce_off_each_other(a, b):
    # Vector from the center of a to the center of b
    dx = b.x - a.x
    dy = b.y - a.y
    distance = (dx * dx + dy * dy) ** 0.5
    if distance == 0 or distance > 2 * RADIUS:
        return

    # Same direction, with length 1
    dx /= distance
    dy /= distance

    # How fast do they approach each other along this direction?
    approach = (a.speed_x - b.speed_x) * dx + (a.speed_y - b.speed_y) * dy
    if approach <= 0:
        return  # they already move apart

    # Pucks of the same mass exchange this part of their speed
    a.speed_x -= approach * dx
    a.speed_y -= approach * dy
    b.speed_x += approach * dx
    b.speed_y += approach * dy


def simulation():
    # The shape is built only once
    shape = cylinder(r=RADIUS, h=5) - cylinder(r=3, h=5).up(3)

    orange = Puck(20, 30, 70, 45, "orange")
    blue = Puck(70, 60, -30, 20, "steelblue")

    while True:
        yield [orange.solid(shape), blue.solid(shape)]

        for puck in (orange, blue):
            puck.move()
            puck.bounce_off_border()
        bounce_off_each_other(orange, blue)


# Visible in all frames
table = cube([TABLE_SIZE, TABLE_SIZE, 2]).down(2)
show(table.color("lightgray"))

animate(simulation(), fps=FPS)
