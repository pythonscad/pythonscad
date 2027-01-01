/*
 *  PythonSCAD (www.pythonscad.org)
 *
 *  This program is free software; you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation; either version 2 of the License, or
 *  (at your option) any later version.
 *
 *  This program is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 */

#include <Python.h>

#include "py_animate.h"

#include <cmath>
#include <cstddef>
#include <deque>
#include <memory>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "genlang/genlang.h"
#include "pyfunctions.h"
#include "pyopenscad.h"
#include "python_public.h"
#include "utils/printutils.h"

namespace {

// An animation may be endless. Older frames are dropped beyond this number.
constexpr size_t MAX_RECORDED_FRAMES = 10000;

struct Frame {
  std::shared_ptr<AbstractNode> node;
  std::vector<SelectedObject> handles;
};

struct Animation {
  PyObject *iterator = nullptr;  // owned, nullptr once there are no more frames
  // What the script passed to show() itself, visible in all frames
  std::vector<std::shared_ptr<AbstractNode>> scenery;
  std::vector<SelectedObject> sceneryHandles;
  std::deque<Frame> frames;
  PythonAnimationState state;
};

std::unique_ptr<Animation> animation;
unsigned generation = 0;

// A key which was hit and released between two frames must not get lost
std::set<std::string> keysHeld;
std::set<std::string> keysHit;

// Needs the GIL
void finish(Animation& anim, bool failed)
{
  anim.state.finished = true;
  anim.state.failed = failed;
  Py_CLEAR(anim.iterator);  // runs pending `finally` blocks of a generator
}

bool recordNextFrame(Animation& anim)
{
  if (anim.state.finished) return false;

  bool recorded = false;
  shows = anim.scenery;
  python_result_handle = anim.sceneryHandles;
  const std::string output = python_run_captured([&]() -> PyObject * {
    PyObject *scene = PyIter_Next(anim.iterator);
    if (scene == nullptr) {
      const bool failed = PyErr_Occurred() != nullptr;
      if (failed) {
        // Keep the exception for the caller while the iterator is released
        PyObject *type, *value, *traceback;
        PyErr_Fetch(&type, &value, &traceback);
        finish(anim, true);
        PyErr_Restore(type, value, traceback);
        return nullptr;
      }
      finish(anim, false);
      Py_RETURN_NONE;
    }
    // A bare `yield` is fine for a generator which calls show() itself
    if (scene != Py_None) {
      python_show_core(scene);
      python_result_obj = nullptr;  // it does not own the scene
    }
    Py_DECREF(scene);
    if (PyErr_Occurred()) {
      PyObject *type, *value, *traceback;
      PyErr_Fetch(&type, &value, &traceback);
      finish(anim, true);
      PyErr_Restore(type, value, traceback);
      return nullptr;
    }
    recorded = true;
    if (anim.state.limit > 0 && anim.state.end + 1 >= anim.state.limit) finish(anim, false);
    Py_RETURN_NONE;
  });
  keysHit.clear();  // all calls of keys() for this frame have seen them
  if (!output.empty()) LOG(message_group::Error, Location::NONE, "", output.c_str());
  if (!recorded) {
    shows.clear();
    return false;
  }

  show_final();
  anim.frames.push_back({genlang_result_node, python_result_handle});
  anim.state.end++;
  if (anim.frames.size() > MAX_RECORDED_FRAMES) {
    anim.frames.pop_front();
    anim.state.first++;
  }
  return true;
}

}  // namespace

PythonAnimationState python_animation_state()
{
  return animation ? animation->state : PythonAnimationState{};
}

bool python_animation_seek(size_t frame)
{
  if (!animation) return false;
  Animation& anim = *animation;

  // Keys which were hit during a replay are not meant for the next new frame
  if (frame < anim.state.end) keysHit.clear();

  bool found = frame >= anim.state.first;
  while (found && frame >= anim.state.end) found = recordNextFrame(anim);
  if (found) anim.state.current = frame;

  // Also when the frame does not exist: computing it has changed the result
  if (!anim.frames.empty()) {
    if (anim.state.current < anim.state.first) anim.state.current = anim.state.first;
    const Frame& selected = anim.frames[anim.state.current - anim.state.first];
    genlang_result_node = selected.node;
    python_result_handle = selected.handles;
  }
  return found;
}

void python_animation_reset()
{
  if (!animation) return;
  // Detach first, closing a generator can run arbitrary Python code
  const std::unique_ptr<Animation> old = std::move(animation);
  const PyGILState_STATE gil = PyGILState_Ensure();
  Py_CLEAR(old->iterator);
  PyErr_Clear();
  PyGILState_Release(gil);
}

bool python_animation_start()
{
  if (!animation) return false;
  animation->scenery = shows;
  animation->sceneryHandles = python_result_handle;
  if (python_animation_seek(0)) return true;

  if (!animation->state.failed) {
    LOG(message_group::Warning, "animate() did not get any frames");
  }
  shows = animation->scenery;
  python_result_handle = animation->sceneryHandles;
  python_animation_reset();
  return false;
}

PyObject *python_animate(PyObject *self, PyObject *args, PyObject *kwargs)
{
  char *kwlist[] = {"scenes", "fps", "frames", NULL};
  PyObject *scenes = nullptr;
  double fps = 25;
  PyObject *frames = Py_None;
  if (!PyArg_ParseTupleAndKeywords(args, kwargs, "O|dO:animate", kwlist, &scenes, &fps, &frames)) {
    return nullptr;
  }
  if (!std::isfinite(fps) || fps <= 0) {
    PyErr_SetString(PyExc_ValueError, "animate(): fps must be positive");
    return nullptr;
  }
  size_t limit = 0;
  if (frames != Py_None) {
    const long value = PyLong_AsLong(frames);
    if (value == -1 && PyErr_Occurred()) return nullptr;
    if (value <= 0) {
      PyErr_SetString(PyExc_ValueError, "animate(): frames must be positive");
      return nullptr;
    }
    limit = static_cast<size_t>(value);
  }
  if (PyFunction_Check(scenes) || PyMethod_Check(scenes)) {
    PyErr_SetString(PyExc_TypeError,
                    "animate() needs a generator, not a function. Call the function: animate(f())");
    return nullptr;
  }
  // A solid is iterable as well, over its children
  if (PyObject_IsInstance(scenes, reinterpret_cast<PyObject *>(&PyOpenSCADType)) == 1) {
    PyErr_SetString(PyExc_TypeError,
                    "animate() needs a generator or another iterable of solids, not a single solid");
    return nullptr;
  }
  PyObject *iterator = PyObject_GetIter(scenes);
  if (iterator == nullptr) return nullptr;

  if (pythonDryRun) {
    Py_DECREF(iterator);
    Py_RETURN_NONE;
  }
  if (animation) {
    LOG(message_group::Warning, "animate() was called more than once, the last call is used");
    python_animation_reset();
  }
  animation = std::make_unique<Animation>();
  animation->iterator = iterator;
  animation->state.active = true;
  animation->state.generation = ++generation;
  animation->state.fps = fps;
  animation->state.limit = limit;
  Py_RETURN_NONE;
}

void python_key_event(const std::string& name, bool pressed)
{
  if (pressed) {
    keysHeld.insert(name);
    keysHit.insert(name);
  } else {
    keysHeld.erase(name);
  }
}

void python_keys_clear()
{
  keysHeld.clear();
  keysHit.clear();
}

PyObject *python_keys(PyObject *self, PyObject *args)
{
  if (animation) animation->state.usesKeys = true;
  PyObject *result = PyFrozenSet_New(nullptr);
  if (result == nullptr) return nullptr;
  for (const auto *names : {&keysHeld, &keysHit}) {
    for (const auto& name : *names) {
      PyObject *item = PyUnicode_FromStringAndSize(name.data(), static_cast<Py_ssize_t>(name.size()));
      // PySet_Add() may fill a new frozenset
      if (item == nullptr || PySet_Add(result, item) < 0) {
        Py_XDECREF(item);
        Py_DECREF(result);
        return nullptr;
      }
      Py_DECREF(item);
    }
  }
  return result;
}
