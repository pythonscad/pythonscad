# Animation

## animate

Animate the solids which a generator yields, one per frame.

**Syntax:** `animate(scenes, fps=25, frames=None)`

| Parameter | Description |
| --------- | ----------- |
| `scenes`  | Generator, or any other iterable, of solids or lists of solids |
| `fps`     | Frames per second for the playback |
| `frames`  | Number of frames. By default all that the generator yields |

```python
from pythonscad import *

def spring():
    x, v = 20, 0
    weight = cube(10, center=True)     # built only once
    while True:                        # no fixed end
        yield weight.right(x)
        v -= x * 0.02                  # uses the values of the last frame
        x += v

animate(spring())
```

The script runs once. After that the generator continues from frame to frame and
its local variables keep their values. This makes simulations possible, where each
frame depends on the one before. The length need not be known.

- What the script passes to `show()` itself is visible in all frames.
- A frame can also be a list of solids.
- The generator should yield new objects. To move a part, yield `part.right(x)`.
- Nothing is animated when the script runs in plain Python (`pip install pythonscad`).

### In the GUI

Preview (F5) runs the script from the beginning and plays the animation in the
Animate panel. The slider goes back to all frames computed so far, and playing
continues from there. When the generator ends, the recorded frames are repeated.
The last 10000 frames are kept.

Render (F6) renders the frame on display. After a change to the script or to the
Customizer it runs the script again and renders the first frame.

*Dump Pictures* saves each frame as an image while the animation is playing.

### On the command line

`--animate` writes the first N frames, or fewer if the generator ends before:

```bash
pythonscad --trust-python --animate 100 -o frame.png spring.py
```

With `--animate-sharding`, each process also has to compute the frames before its own.

## keys

Get the names of the keys which are pressed, to control an animation or a game.

**Syntax:** `keys()`

```python
from pythonscad import *

def drive():
    x = 0
    while True:
        yield cube(10).right(x)
        pressed = keys()
        if "left" in pressed:
            x -= 2
        if "right" in pressed:
            x += 2

animate(drive())
```

The result is a set of names: `left`, `right`, `up`, `down`, `space`, `enter`,
`escape`, `tab`, `backspace`, `shift`, `ctrl`, or the character itself in lower
case, such as `a`, `1` or `+`.

A key counts as long as it is held down. A key which was only hit for a moment
between two frames is reported once, so that it does not get lost.

The 3D view must have the focus. It gets it when the script calls `keys()` for
the first time. Click into the view to get it back. Function keys and shortcuts
with Ctrl still control PythonSCAD. Without a GUI the set is always empty.

## Animation with the time

Without `animate()`, the whole script runs again for each frame. The variable `t`
goes from 0 to 1 and `phi` is `2 * PI * t`. This suits motions which can be
calculated directly from the time. Set FPS and Steps in the Animate panel to start.

```python
from pythonscad import *

cube(10).rotate([0, 0, t * 360]).show()
```
