#pragma once

#include <cstddef>
#include <string>

/*
 * Animations whose frames are produced by the script, one after the other:
 *
 *   def simulation():
 *     x, v = 0, 10
 *     while True:
 *       v, x = v - 0.1 * x, x + v
 *       yield cube(10).right(x)
 *   animate(simulation(), fps=25)
 *
 * The script runs once. Afterwards the frontend asks for frames, and only as
 * many as needed are pulled out of the iterator. An iterator cannot go back,
 * so the node tree of each frame is recorded to replay it.
 *
 * No Python types here, so that the GUI can include this header.
 */

struct PythonAnimationState {
  bool active = false;
  unsigned generation = 0;  // differs for each run of a script which calls animate()
  double fps = 0;
  size_t limit = 0;       // number of frames the script asked for, 0 if it is open
  size_t first = 0;       // first frame which is still recorded
  size_t end = 0;         // one past the last recorded frame
  size_t current = 0;     // frame selected last
  bool finished = false;  // there are no more frames than the recorded ones
  bool failed = false;    // finished, because the script raised an exception
  bool usesKeys = false;  // the script has called keys()
};

PythonAnimationState python_animation_state();

// Make a frame the result of the script (genlang_result_node), computing it and
// those before it when they are not recorded yet. Returns false and keeps the
// selected frame when there is no such frame. Python errors are logged.
bool python_animation_seek(size_t frame);

// Forget the animation. Called before the interpreter is reused for another run.
void python_animation_reset();

// Called at the end of a script run. Selects the first frame and returns true
// if the script called animate().
bool python_animation_start();

// Key presses for keys(). Names are "left", "space", "a", "1" and so on.
void python_key_event(const std::string& name, bool pressed);
void python_keys_clear();
