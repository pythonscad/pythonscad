"""Pong for two players. Press F5 to start.

Left player:  W and S
Right player: cursor up and cursor down
Space:        serve

The 3D view needs the focus, click into it if the keys do not work.
"""
from pythonscad import *

WIDTH = 160
HEIGHT = 100
PADDLE_LENGTH = 22
PADDLE_WIDTH = 4
BALL_RADIUS = 3
FPS = 30

PADDLE_SPEED = 90 / FPS  # mm per frame
BALL_SPEED = 80 / FPS
SPEED_UP = 1.05  # with each hit


class Paddle:
    def __init__(self, x, key_up, key_down, color):
        self.x = x
        self.y = HEIGHT / 2
        self.key_up = key_up
        self.key_down = key_down
        self.score = 0
        self.solid = cube([PADDLE_WIDTH, PADDLE_LENGTH, 6], center=True).color(color)

    def move(self, pressed):
        if self.key_up in pressed:
            self.y += PADDLE_SPEED
        if self.key_down in pressed:
            self.y -= PADDLE_SPEED
        # Stay on the court
        self.y = max(PADDLE_LENGTH / 2, min(HEIGHT - PADDLE_LENGTH / 2, self.y))

    def touches(self, ball):
        close_x = abs(ball.x - self.x) < PADDLE_WIDTH / 2 + BALL_RADIUS
        close_y = abs(ball.y - self.y) < PADDLE_LENGTH / 2 + BALL_RADIUS
        return close_x and close_y


class Ball:
    def __init__(self):
        self.solid = sphere(r=BALL_RADIUS, fn=24).color("white")
        self.direction = 1  # of the next serve
        self.reset()

    def reset(self):
        self.x = WIDTH / 2
        self.y = HEIGHT / 2
        self.speed_x = 0
        self.speed_y = 0

    def serve(self):
        self.speed_x = BALL_SPEED * self.direction
        self.speed_y = BALL_SPEED * 0.4

    def move(self):
        self.x += self.speed_x
        self.y += self.speed_y
        if self.y < BALL_RADIUS:
            self.speed_y = abs(self.speed_y)
        if self.y > HEIGHT - BALL_RADIUS:
            self.speed_y = -abs(self.speed_y)

    def bounce_off(self, paddle):
        speed = abs(self.speed_x) * SPEED_UP
        self.speed_x = speed if self.x > paddle.x else -speed
        # Hitting it off center changes the angle
        self.speed_y += (self.y - paddle.y) / PADDLE_LENGTH * BALL_SPEED


def score_board(left, right):
    score = f"{left.score} : {right.score}"
    return text(score, size=10, halign="center").translate([WIDTH / 2, HEIGHT + 8, 0])


def game():
    left = Paddle(6, "w", "s", "orange")
    right = Paddle(WIDTH - 6, "up", "down", "steelblue")
    ball = Ball()

    while True:
        yield [
            left.solid.translate([left.x, left.y, 0]),
            right.solid.translate([right.x, right.y, 0]),
            ball.solid.translate([ball.x, ball.y, 0]),
            score_board(left, right).linear_extrude(1).color("gray"),
        ]

        pressed = keys()
        left.move(pressed)
        right.move(pressed)

        if "space" in pressed and ball.speed_x == 0:
            ball.serve()
        ball.move()

        for paddle in (left, right):
            if paddle.touches(ball):
                ball.bounce_off(paddle)

        if ball.x < 0:
            right.score += 1
            ball.direction = 1
            ball.reset()
        if ball.x > WIDTH:
            left.score += 1
            ball.direction = -1
            ball.reset()


# Look at the court from above
rendervars(vpt=[WIDTH / 2, HEIGHT / 2 + 8, 0], vpr=[20, 0, 0], vpd=450)

show(cube([WIDTH, HEIGHT, 1]).down(4).color("darkgreen"))
animate(game(), fps=FPS)
