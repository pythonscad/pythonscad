/*
 *  OpenSCAD (www.openscad.org)
 *  Copyright (C) 2009-2011 Clifford Wolf <clifford@clifford.at> and
 *                          Marius Kintel <marius@kintel.net>
 *
 *  This program is free software; you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation; either version 2 of the License, or
 *  (at your option) any later version.
 *
 *  As a special exception, you have permission to link this program
 *  with the CGAL library and distribute executables, as long as you
 *  follow the requirements of the GNU GPL in regard to all of the
 *  software in the executable aside from CGAL.
 *
 *  This program is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with this program; if not, write to the Free Software
 *  Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA  02111-1307  USA
 *
 */

#include "genlang/genlang.h"
#include <Python.h>
#include "pyopenscad.h"
#include <TransformNode.h>
#include <Tree.h>
#include <GeometryEvaluator.h>
#include <PolySetUtils.h>
#include <primitives.h>
#include "pyfunctions.h"
#include "glview/ColorMap.h"
#include "glview/RenderSettings.h"
#include <algorithm>
#include <cmath>
#include <map>
#include <set>

PyObject *python_mesh_core(PyObject *obj, bool tessellate, bool color)
{
  PyObject *dummydict = nullptr;
  std::shared_ptr<AbstractNode> child = PyOpenSCADObjectToNodeMulti(obj, &dummydict);
  auto dummydict_owner = py_owned(dummydict);
  if (child == NULL) return propagate_or_typeerror("Invalid type for  Object in mesh \n");
  Tree tree(child, "");
  GeometryEvaluator geomevaluator(tree);
  const auto& scheme = ColorMap::instance().colorSchemeOrDefault(RenderSettings::inst()->colorscheme);
  const auto material = ColorMap::getColor(scheme, RenderColor::CGAL_FACE_FRONT_COLOR);
  const auto cutout = ColorMap::getColor(scheme, RenderColor::CGAL_FACE_BACK_COLOR);
  std::shared_ptr<const Geometry> geom = geomevaluator.evaluateGeometry(*tree.root(), true);
  std::shared_ptr<const PolySet> ps = PolySetUtils::getGeometryAsPolySet(geom);

  if (ps != nullptr) {
    if (tessellate == true) {
      ps = PolySetUtils::tessellate_faces(*ps);
    }
    // Now create Python Point array
    PyObject *ptarr = PyList_New(ps->vertices.size());
    for (unsigned int i = 0; i < ps->vertices.size(); i++) {
      PyObject *coord = PyList_New(3);
      for (int j = 0; j < 3; j++) PyList_SetItem(coord, j, PyFloat_FromDouble(ps->vertices[i][j]));
      PyList_SetItem(ptarr, i, coord);
    }
    Py_XINCREF(ptarr);
    // Now create Python Point array
    PyObject *polarr = PyList_New(ps->indices.size());
    for (unsigned int i = 0; i < ps->indices.size(); i++) {
      PyObject *face = PyList_New(ps->indices[i].size());
      for (unsigned int j = 0; j < ps->indices[i].size(); j++)
        PyList_SetItem(face, j, PyLong_FromLong(ps->indices[i][j]));
      PyList_SetItem(polarr, i, face);
    }
    Py_XINCREF(polarr);
    if (color) {
      // Now create Python Color array
      PyObject *colorarr = PyList_New(ps->colors.size());
      for (unsigned int i = 0; i < ps->colors.size(); i++) {
        const auto resolved = ps->colors[i].resolved(material, cutout);
        PyObject *color = PyList_New(4);
        PyList_SetItem(color, 0, PyFloat_FromDouble(resolved.r()));
        PyList_SetItem(color, 1, PyFloat_FromDouble(resolved.g()));
        PyList_SetItem(color, 2, PyFloat_FromDouble(resolved.b()));
        PyList_SetItem(color, 3, PyFloat_FromDouble(resolved.a()));
        PyList_SetItem(colorarr, i, color);
      }

      // Now create Python Color indices array
      PyObject *colorindarr = PyList_New(ps->color_indices.size());
      for (unsigned int i = 0; i < ps->color_indices.size(); i++) {
        PyList_SetItem(colorindarr, i, PyLong_FromLong(ps->color_indices[i]));
      }
      PyObject *result = PyTuple_New(4);
      PyTuple_SetItem(result, 0, ptarr);
      PyTuple_SetItem(result, 1, polarr);
      PyTuple_SetItem(result, 2, colorarr);
      PyTuple_SetItem(result, 3, colorindarr);
      return result;
    }

    PyObject *result = PyTuple_New(2);
    PyTuple_SetItem(result, 0, ptarr);
    PyTuple_SetItem(result, 1, polarr);
    return result;
  }
  if (auto polygon2d = std::dynamic_pointer_cast<const Polygon2d>(geom)) {
    const std::vector<Outline2d> outlines = polygon2d->outlines();
    PyObject *pyth_outlines = PyList_New(outlines.size());
    for (unsigned int i = 0; i < outlines.size(); i++) {
      const Outline2d& outline = outlines[i];
      int items = outline.vertices.size();
      if (color) items++;
      PyObject *pyth_outline = PyList_New(items);
      int ind = 0;
      if (color) {
        const auto resolved = outline.color.resolved(material, cutout);
        PyObject *pyth_col = PyList_New(4);
        PyList_SetItem(pyth_col, 0, PyFloat_FromDouble(resolved.r()));
        PyList_SetItem(pyth_col, 1, PyFloat_FromDouble(resolved.g()));
        PyList_SetItem(pyth_col, 2, PyFloat_FromDouble(resolved.b()));
        PyList_SetItem(pyth_col, 3, PyFloat_FromDouble(resolved.a()));
        PyList_SetItem(pyth_outline, ind++, pyth_col);
      }
      for (unsigned int j = 0; j < outline.vertices.size(); j++) {
        Vector2d pt = outline.vertices[j];
        PyObject *pyth_pt = PyList_New(2);
        for (int k = 0; k < 2; k++) PyList_SetItem(pyth_pt, k, PyFloat_FromDouble(pt[k]));
        PyList_SetItem(pyth_outline, ind++, pyth_pt);
      }
      PyList_SetItem(pyth_outlines, i, pyth_outline);
    }
    return pyth_outlines;
  }
  Py_RETURN_NONE;
}

PyObject *python_mesh(PyObject *self, PyObject *args, PyObject *kwargs)
{
  char *kwlist[] = {"obj", "triangulate", "color", NULL};
  PyObject *obj = NULL;
  PyObject *tess = NULL;
  PyObject *color = Py_False;
  if (!PyArg_ParseTupleAndKeywords(args, kwargs, "O|OO", kwlist, &obj, &tess, &color)) {
    PyErr_SetString(PyExc_TypeError, "error during parsing\n");
    return NULL;
  }
  return python_mesh_core(obj, tess == Py_True, color == Py_True);
}

PyObject *python_oo_mesh(PyObject *obj, PyObject *args, PyObject *kwargs)
{
  char *kwlist[] = {"triangulate", "color", NULL};
  PyObject *tess = NULL;
  PyObject *color = Py_False;
  if (!PyArg_ParseTupleAndKeywords(args, kwargs, "|OO", kwlist, &tess, &color)) {
    PyErr_SetString(PyExc_TypeError, "error during parsing\n");
    return NULL;
  }
  return python_mesh_core(obj, tess == Py_True, color == Py_True);
}

PyObject *python_inside_core(PyObject *pyobj, PyObject *pypoint)
{
  PyObject *dummydict = nullptr;
  Vector3d vec3 = Vector3d::Zero();
  std::shared_ptr<AbstractNode> node = PyOpenSCADObjectToNode(pyobj, &dummydict);
  auto dummydict_owner = py_owned(dummydict);
  if (node == nullptr) {
    PyErr_SetString(PyExc_TypeError, "Object must be a solid\n");
    return nullptr;
  }
  if (python_vectorval(pypoint, 1, 3, &(vec3[0]), &(vec3[1]), &(vec3[2]), nullptr)) {
    PyErr_SetString(PyExc_TypeError, "must specify a point to check\n");
    return nullptr;
  }
  const std::shared_ptr<const PolygonNode> polygonnode =
    std::dynamic_pointer_cast<const PolygonNode>(node);
  if (polygonnode != nullptr) {
    auto geom = polygonnode->createGeometry();
    const Polygon2d poly2 = dynamic_cast<const Polygon2d&>(*geom);
    Vector2d vec2(vec3[0], vec3[1]);
    if (poly2.point_location(vec2) >= PointLocation2d::OnVertex) Py_RETURN_TRUE;
    else Py_RETURN_FALSE;
  }

  const std::shared_ptr<const PolyhedronNode> polyhedronnode =
    std::dynamic_pointer_cast<const PolyhedronNode>(node);
  if (polyhedronnode != nullptr) {
    auto geom = polyhedronnode->createGeometry();
    const PolySet ps = dynamic_cast<const PolySet&>(*geom);
    if (ps.point_inside(vec3)) Py_RETURN_TRUE;
    else Py_RETURN_FALSE;
  }

  Tree tree(node, "");
  GeometryEvaluator geomevaluator(tree);
  std::shared_ptr<const Geometry> geom = geomevaluator.evaluateGeometry(*tree.root(), true);
  std::shared_ptr<const PolySet> ps = PolySetUtils::getGeometryAsPolySet(geom);
  if (auto poly2 = std::dynamic_pointer_cast<const Polygon2d>(geom)) {
    Vector2d vec2(vec3[0], vec3[1]);
    if (poly2->point_location(vec2) >= PointLocation2d::OnVertex) Py_RETURN_TRUE;
    else Py_RETURN_FALSE;
  }
  if (ps != nullptr) {
    if (ps->point_inside(vec3)) Py_RETURN_TRUE;
    else Py_RETURN_FALSE;
  }
  Py_RETURN_NONE;
}

PyObject *python_inside(PyObject *self, PyObject *args, PyObject *kwargs)
{
  char *kwlist[] = {"obj", "point", NULL};
  PyObject *obj = NULL;
  PyObject *pypoint;
  if (!PyArg_ParseTupleAndKeywords(args, kwargs, "OO", kwlist, &obj, &pypoint)) {
    PyErr_SetString(PyExc_TypeError, "error during parsing\n");
    return NULL;
  }
  return python_inside_core(obj, pypoint);
}

PyObject *python_oo_inside(PyObject *obj, PyObject *args, PyObject *kwargs)
{
  char *kwlist[] = {"point", NULL};
  PyObject *pypoint;
  if (!PyArg_ParseTupleAndKeywords(args, kwargs, "O", kwlist, &pypoint)) {
    PyErr_SetString(PyExc_TypeError, "error during parsing\n");
    return NULL;
  }
  return python_inside_core(obj, pypoint);
}

PyObject *python_bbox_core(PyObject *obj)
{
  // Get position and size attributes from the object
  PyObject *position_key = PyUnicode_FromString("position");
  PyObject *size_key = PyUnicode_FromString("size");

  PyObject *position = python__getitem__(obj, position_key);
  PyObject *size = python__getitem__(obj, size_key);

  Py_DECREF(position_key);
  Py_DECREF(size_key);

  if (position == Py_None || size == Py_None) {
    if (position != Py_None) Py_DECREF(position);
    if (size != Py_None) Py_DECREF(size);
    Py_RETURN_NONE;
  }

  // `size` may be a PyOpenSCADVector, plain list, or NumPy array.
  bool is_2d = false;
  if (PyObject_TypeCheck(size, &PyOpenSCADVectorType)) {
    is_2d = ((PyOpenSCADVectorObject *)size)->dim == 2;
  } else if (python_is_sequence(size)) {
    Py_ssize_t size_length = PySequence_Size(size);
    if (size_length < 0) {
      Py_DECREF(position);
      Py_DECREF(size);
      return NULL;
    }
    is_2d = size_length == 2;
  }

  // Create bounding shape: square for 2D, cube for 3D
  PyObject *bbox_args = PyTuple_New(0);
  PyObject *bbox_kwargs = PyDict_New();
  PyDict_SetItemString(bbox_kwargs, is_2d ? "dim" : "size", size);
  PyDict_SetItemString(bbox_kwargs, "center", Py_False);

  PyObject *bbox_shape =
    is_2d ? python_square(NULL, bbox_args, bbox_kwargs) : python_cube(NULL, bbox_args, bbox_kwargs);
  if (bbox_shape == NULL) {
    Py_DECREF(position);
    Py_DECREF(size);
    Py_DECREF(bbox_args);
    Py_DECREF(bbox_kwargs);
    return NULL;
  }

  // Translate shape to the object's position
  PyObject *bbox_box = python_translate_core(bbox_shape, position);

  // Clean up
  Py_DECREF(position);
  Py_DECREF(size);
  Py_DECREF(bbox_args);
  Py_DECREF(bbox_kwargs);
  Py_DECREF(bbox_shape);

  return bbox_box;
}

PyObject *python_bbox(PyObject *self, PyObject *args, PyObject *kwargs)
{
  char *kwlist[] = {"obj", NULL};
  PyObject *obj = NULL;
  if (!PyArg_ParseTupleAndKeywords(args, kwargs, "O", kwlist, &obj)) {
    PyErr_SetString(PyExc_TypeError, "error during parsing\n");
    return NULL;
  }
  return python_bbox_core(obj);
}

PyObject *python_oo_bbox(PyObject *obj, PyObject *args, PyObject *kwargs)
{
  char *kwlist[] = {NULL};
  if (!PyArg_ParseTupleAndKeywords(args, kwargs, "", kwlist)) {
    PyErr_SetString(PyExc_TypeError, "error during parsing\n");
    return NULL;
  }
  return python_bbox_core(obj);
}

PyObject *python_size_core(PyObject *obj)
{
  PyObject *dummydict = nullptr;
  std::shared_ptr<AbstractNode> child = PyOpenSCADObjectToNodeMulti(obj, &dummydict);
  auto dummydict_owner = py_owned(dummydict);
  if (child == NULL) {
    if (PyErr_Occurred()) return NULL;
    Py_RETURN_NONE;
  }
  Tree tree(child, "");
  GeometryEvaluator geomevaluator(tree);
  std::shared_ptr<const Geometry> geom = geomevaluator.evaluateGeometry(*tree.root(), true);

  // Handle 2D geometry (Polygon2d) — same vector type as 3D, dim=2
  if (auto poly2d = std::dynamic_pointer_cast<const Polygon2d>(geom)) {
    BoundingBox bbox = poly2d->getBoundingBox();
    Vector3d bmin = bbox.min();
    Vector3d bmax = bbox.max();
    Vector3d size(bmax[0] - bmin[0], bmax[1] - bmin[1], 0);
    return python_fromvector(size, 2);
  }

  std::shared_ptr<const PolySet> ps = PolySetUtils::getGeometryAsPolySet(geom);
  if (ps != nullptr && ps->vertices.size() > 0) {
    Vector3d pmin = ps->vertices[0];
    Vector3d pmax = pmin;
    for (const auto& pt : ps->vertices) {
      for (int i = 0; i < 3; i++) {
        if (pt[i] > pmax[i]) pmax[i] = pt[i];
        if (pt[i] < pmin[i]) pmin[i] = pt[i];
      }
    }
    Vector3d size = pmax - pmin;
    return python_fromvector(size);
  }
  Py_RETURN_NONE;
}

PyObject *python_position_core(PyObject *obj)
{
  PyObject *dummydict = nullptr;
  std::shared_ptr<AbstractNode> child = PyOpenSCADObjectToNodeMulti(obj, &dummydict);
  auto dummydict_owner = py_owned(dummydict);
  if (child == NULL) {
    if (PyErr_Occurred()) return NULL;
    Py_RETURN_NONE;
  }
  Tree tree(child, "");
  GeometryEvaluator geomevaluator(tree);
  std::shared_ptr<const Geometry> geom = geomevaluator.evaluateGeometry(*tree.root(), true);

  // Handle 2D geometry (Polygon2d) — same vector type as 3D, dim=2
  if (auto poly2d = std::dynamic_pointer_cast<const Polygon2d>(geom)) {
    BoundingBox bbox = poly2d->getBoundingBox();
    Vector3d bmin = bbox.min();
    return python_fromvector(Vector3d(bmin[0], bmin[1], 0), 2);
  }

  std::shared_ptr<const PolySet> ps = PolySetUtils::getGeometryAsPolySet(geom);
  if (ps != nullptr && ps->vertices.size() > 0) {
    Vector3d pmin = ps->vertices[0];
    for (const auto& pt : ps->vertices) {
      for (int i = 0; i < 3; i++) {
        if (pt[i] < pmin[i]) pmin[i] = pt[i];
      }
    }
    return python_fromvector(pmin);
  }
  Py_RETURN_NONE;
}

PyObject *python_size(PyObject *self, PyObject *args, PyObject *kwargs)
{
  char *kwlist[] = {"obj", NULL};
  PyObject *obj = NULL;
  if (!PyArg_ParseTupleAndKeywords(args, kwargs, "O", kwlist, &obj)) {
    PyErr_SetString(PyExc_TypeError, "error during parsing size(obj)\n");
    return NULL;
  }
  return python_size_core(obj);
}

PyObject *python_position(PyObject *self, PyObject *args, PyObject *kwargs)
{
  char *kwlist[] = {"obj", NULL};
  PyObject *obj = NULL;
  if (!PyArg_ParseTupleAndKeywords(args, kwargs, "O", kwlist, &obj)) {
    PyErr_SetString(PyExc_TypeError, "error during parsing position(obj)\n");
    return NULL;
  }
  return python_position_core(obj);
}

PyObject *python_separate_core(PyObject *obj)
{
  PyObject *dummydict = nullptr;
  PyTypeObject *type = PyOpenSCADObjectType(obj);
  std::shared_ptr<AbstractNode> child = PyOpenSCADObjectToNodeMulti(obj, &dummydict);
  auto dummydict_owner = py_owned(dummydict);
  if (child == NULL) return propagate_or_typeerror("Invalid type for  Object in separate \n");
  Tree tree(child, "");
  GeometryEvaluator geomevaluator(tree);
  std::shared_ptr<const Geometry> geom = geomevaluator.evaluateGeometry(*tree.root(), true);
  std::shared_ptr<const PolySet> ps = PolySetUtils::getGeometryAsPolySet(geom);

  if (ps != nullptr) {
    // setup databases
    intList empty_list;
    std::vector<intList> pt2tri;

    std::vector<int> vert_db;
    for (size_t i = 0; i < ps->vertices.size(); i++) {
      vert_db.push_back(-1);
      pt2tri.push_back(empty_list);
    }

    std::vector<int> tri_db;
    for (size_t i = 0; i < ps->indices.size(); i++) {
      tri_db.push_back(-1);
      for (auto ind : ps->indices[i]) pt2tri[ind].push_back(i);
    }

    // now sort for objects
    int obj_num = 0;
    for (size_t i = 0; i < vert_db.size(); i++) {
      if (vert_db[i] != -1) continue;
      std::vector<int> vert_todo;
      vert_todo.push_back(i);
      while (vert_todo.size() > 0) {
        int vert_ind = vert_todo[vert_todo.size() - 1];
        vert_todo.pop_back();
        if (vert_db[vert_ind] != -1) continue;
        vert_db[vert_ind] = obj_num;
        for (int tri_ind : pt2tri[vert_ind]) {
          if (tri_db[tri_ind] != -1) continue;
          tri_db[tri_ind] = obj_num;
          for (int vert1_ind : ps->indices[tri_ind]) {
            if (vert_db[vert1_ind] != -1) continue;
            vert_todo.push_back(vert1_ind);
          }
        }
      }
      obj_num++;
    }

    PyObject *objects = PyList_New(obj_num);
    for (int i = 0; i < obj_num; i++) {
      // create a polyhedron for each
      DECLARE_INSTANCE();
      auto node = std::make_shared<PolyhedronNode>(instance);
      node->convexity = 2;
      std::vector<int> vert_map;
      for (size_t j = 0; j < ps->vertices.size(); j++) {
        if (vert_db[j] == i) {
          vert_map.push_back(node->points.size());
          node->points.push_back(ps->vertices[j]);
        } else vert_map.push_back(-1);
      }
      for (size_t j = 0; j < ps->indices.size(); j++) {
        if (tri_db[j] == i) {
          IndexedFace face_map;
          for (auto ind : ps->indices[j]) {
            face_map.push_back(vert_map[ind]);
          }
          std::reverse(face_map.begin(), face_map.end());
          node->faces.push_back(face_map);
        }
      }
      PyList_SetItem(objects, i, PyOpenSCADObjectFromNode(type, node));
    }
    return objects;
  }
  Py_RETURN_NONE;
}

PyObject *python_separate(PyObject *self, PyObject *args, PyObject *kwargs)
{
  char *kwlist[] = {"obj", NULL};
  PyObject *obj = NULL;
  if (!PyArg_ParseTupleAndKeywords(args, kwargs, "O", kwlist, &obj)) {
    PyErr_SetString(PyExc_TypeError, "error during parsing\n");
    return NULL;
  }
  return python_separate_core(obj);
}

PyObject *python_oo_separate(PyObject *obj, PyObject *args, PyObject *kwargs)
{
  char *kwlist[] = {NULL};
  if (!PyArg_ParseTupleAndKeywords(args, kwargs, "", kwlist)) {
    PyErr_SetString(PyExc_TypeError, "error during parsing\n");
    return NULL;
  }
  return python_separate_core(obj);
}

// Faces of a PolySet as faces() reports them: coplanar triangles merged (or
// tessellated), with ids for the result list and the faces owning each edge.
// Shared by faces() and edges(), so face ids agree between both.
struct MergedFaces {
  std::shared_ptr<const PolySet> ps;
  PolygonIndices inds;            // outer loops and holes
  std::vector<int> face_parents;  // -1 for outer loops, else index of the parent loop
  std::vector<int> face_id;       // result id of each loop's face, -1 if skipped
  int count = 0;                  // number of faces
  // undirected edge (vertex index pair) -> owning face ids, one entry per loop edge
  std::map<std::pair<int, int>, std::vector<int>> edge_faces;
  // directed edge as it appears in a loop -> owning face id
  std::map<std::pair<int, int>, int> directed_owner;
};

static MergedFaces merge_faces(std::shared_ptr<const PolySet> ps, bool tessellate)
{
  MergedFaces mf;
  if (tessellate) {
    ps = PolySetUtils::tessellate_faces(*ps);
    mf.inds = ps->indices;
    mf.face_parents.assign(mf.inds.size(), -1);
  } else {
    std::vector<Vector4d> normals, new_normals;
    normals = calcTriangleNormals(ps->vertices, ps->indices);
    mf.inds = mergeTriangles(ps->indices, normals, new_normals, mf.face_parents, ps->vertices);
  }
  mf.ps = ps;
  mf.face_id.assign(mf.inds.size(), -1);
  for (size_t j = 0; j < mf.inds.size(); j++)
    if (mf.face_parents[j] == -1 && mf.inds[j].size() >= 3) mf.face_id[j] = mf.count++;
  for (size_t j = 0; j < mf.inds.size(); j++) {
    const int owner = mf.face_parents[j] == -1 ? mf.face_id[j] : mf.face_id[mf.face_parents[j]];
    if (owner < 0) continue;
    const auto& loop = mf.inds[j];
    for (size_t i = 0; i < loop.size(); i++) {
      const int a = loop[i], b = loop[(i + 1) % loop.size()];
      mf.edge_faces[{std::min(a, b), std::max(a, b)}].push_back(owner);
      mf.directed_owner[{a, b}] = owner;
    }
  }
  return mf;
}

// Edges of a 3D object: edges between two different faces (as faces()
// reports them; edges inside a merged face are skipped) and open boundary
// edges. Frame: origin at the edge center, X along the edge (following the
// winding of the lower face id), Z between the normals of the adjacent
// faces (pointing outward), Y = Z x X.
static PyObject *python_edges_3d(PyTypeObject *type, const std::shared_ptr<const PolySet>& ps_in)
{
  const MergedFaces mf = merge_faces(ps_in, false);
  const auto& vertices = mf.ps->vertices;

  std::vector<Vector3d> face_normal(mf.count, Vector3d(0, 0, 0));
  for (size_t j = 0; j < mf.inds.size(); j++)
    if (mf.face_parents[j] == -1 && mf.face_id[j] >= 0)
      face_normal[mf.face_id[j]] = calcTriangleNormal(vertices, mf.inds[j]).head<3>().normalized();

  PyObject *pyth_edges = PyList_New(0);
  int ind = 0;
  for (const auto& [key, owners] : mf.edge_faces) {
    std::vector<int> faces;  // distinct owners, sorted
    for (int f : owners)
      if (std::find(faces.begin(), faces.end(), f) == faces.end()) faces.push_back(f);
    std::sort(faces.begin(), faces.end());
    if (faces.size() == 1 && owners.size() > 1) continue;  // inside one merged face

    // direction as in the loop of the lower face id
    int a = key.first, b = key.second;
    const auto fwd = mf.directed_owner.find({a, b});
    if (fwd == mf.directed_owner.end() || fwd->second != faces[0]) std::swap(a, b);
    const Vector3d p1 = vertices[a], p2 = vertices[b];
    const double len = (p2 - p1).norm();
    if (len <= 0) continue;

    const Vector3d xdir = (p2 - p1) / len;
    const Vector3d& n1 = face_normal[faces[0]];
    const Vector3d& n2 = faces.size() > 1 ? face_normal[faces[1]] : n1;
    Vector3d zdir = n1 + n2;
    if (zdir.norm() < 1e-9) zdir = n1;  // knife edge
    zdir = (zdir - xdir * xdir.dot(zdir)).normalized();
    const Vector3d ydir = zdir.cross(xdir);
    const Vector3d pt = (p1 + p2) / 2.0;
    const double angle =
      faces.size() > 1 ? std::acos(std::clamp(n1.dot(n2), -1.0, 1.0)) * (180.0 / 3.14159265358979323846)
                       : 0.0;

    Matrix4d mat;
    mat << xdir[0], ydir[0], zdir[0], pt[0], xdir[1], ydir[1], zdir[1], pt[1], xdir[2], ydir[2], zdir[2],
      pt[2], 0, 0, 0, 1;

    std::shared_ptr<TransformNode> mult;
    {
      DECLARE_INSTANCE();
      auto edge = std::make_shared<EdgeNode>(instance);
      edge->size = len;
      edge->center = true;
      {
        DECLARE_INSTANCE();
        mult = std::make_shared<TransformNode>(instance, "multmatrix");
        mult->matrix = mat;
        mult->children.push_back(edge);
      }
    }

    PyObject *pyth_edge = PyOpenSCADObjectFromNode(type, mult);
    // plain numbers, so they are carried along unchanged by transformations
    PyObject *dict = ((PyOpenSCADObject *)pyth_edge)->dict;
    PyObject *pyid = PyLong_FromLong(ind++);
    PyDict_SetItemString(dict, "edge_id", pyid);
    Py_DECREF(pyid);
    PyObject *pyfaces = PyList_New(0);
    for (int f : faces) {
      PyObject *pyf = PyLong_FromLong(f);
      PyList_Append(pyfaces, pyf);
      Py_DECREF(pyf);
    }
    PyDict_SetItemString(dict, "face_ids", pyfaces);
    Py_DECREF(pyfaces);
    PyObject *pyangle = PyFloat_FromDouble(angle);
    PyDict_SetItemString(dict, "angle", pyangle);
    Py_DECREF(pyangle);
    PyList_Append(pyth_edges, pyth_edge);
    Py_DECREF(pyth_edge);
  }
  return python_wrap_list_as(pyth_edges, "FrameList");
}

PyObject *python_edges_core(PyObject *obj)
{
  PyObject *dummydict = nullptr;
  PyTypeObject *type = PyOpenSCADObjectType(obj);
  std::shared_ptr<AbstractNode> child = PyOpenSCADObjectToNodeMulti(obj, &dummydict);
  auto dummydict_owner = py_owned(dummydict);
  if (child == NULL) return propagate_or_typeerror("Invalid type for  Object in faces \n");

  Tree tree(child, "");
  GeometryEvaluator geomevaluator(tree);
  std::shared_ptr<const Geometry> geom = geomevaluator.evaluateGeometry(*tree.root(), true);
  const std::shared_ptr<const Polygon2d> poly = std::dynamic_pointer_cast<const Polygon2d>(geom);
  if (poly == nullptr) {
    std::shared_ptr<const PolySet> ps = PolySetUtils::getGeometryAsPolySet(geom);
    if (ps == nullptr || ps->getDimension() != 3) Py_RETURN_NONE;
    return python_edges_3d(type, ps);
  }
  int edgenum = 0;
  Vector3d zdir(0, 0, 0);
  Transform3d trans = poly->getTransform3d();
  for (auto ol : poly->untransformedOutlines()) {
    int n = ol.vertices.size();
    for (int i = 0; i < n; i++) {
      Vector3d p1 = trans * Vector3d(ol.vertices[i][0], ol.vertices[i][1], 0);
      Vector3d p2 = trans * Vector3d(ol.vertices[(i + 1) % n][0], ol.vertices[(i + 1) % n][1], 0);
      Vector3d p3 = trans * Vector3d(ol.vertices[(i + 2) % n][0], ol.vertices[(i + 2) % n][1], 0);
      zdir += (p1 - p2).cross(p2 - p3);
    }
    edgenum += n;
  }
  zdir.normalize();
  PyObject *pyth_edges = PyList_New(edgenum);
  int ind = 0;

  for (auto ol : poly->untransformedOutlines()) {
    int n = ol.vertices.size();
    for (int i = 0; i < n; i++) {
      Vector3d p1 = trans * Vector3d(ol.vertices[i][0], ol.vertices[i][1], 0);
      Vector3d p2 = trans * Vector3d(ol.vertices[(i + 1) % n][0], ol.vertices[(i + 1) % n][1], 0);
      Vector3d pt = (p1 + p2) / 2.0;
      Vector3d xdir = (p2 - p1).normalized();
      Vector3d ydir = xdir.cross(zdir).normalized();

      Matrix4d mat;
      mat << xdir[0], ydir[0], zdir[0], pt[0], xdir[1], ydir[1], zdir[1], pt[1], xdir[2], ydir[2],
        zdir[2], pt[2], 0, 0, 0, 1;

      DECLARE_INSTANCE();
      auto edge = std::make_shared<EdgeNode>(instance);
      edge->size = (p2 - p1).norm();
      edge->center = true;
      {
        DECLARE_INSTANCE();
        auto mult = std::make_shared<TransformNode>(instance, "multmatrix");
        mult->matrix = mat;
        mult->children.push_back(edge);

        PyObject *pyth_edge = PyOpenSCADObjectFromNode(type, mult);
        // marks the object as an edge (a line) for the Frame methods
        PyObject *pyid = PyLong_FromLong(ind);
        PyDict_SetItemString(((PyOpenSCADObject *)pyth_edge)->dict, "edge_id", pyid);
        Py_DECREF(pyid);
        PyList_SetItem(pyth_edges, ind++, pyth_edge);
      }
    }
  }
  return python_wrap_list_as(pyth_edges, "FrameList");
}

PyObject *python_edges(PyObject *self, PyObject *args, PyObject *kwargs)
{
  char *kwlist[] = {"obj", NULL};
  PyObject *obj = NULL;
  if (!PyArg_ParseTupleAndKeywords(args, kwargs, "O", kwlist, &obj)) {
    PyErr_SetString(PyExc_TypeError, "error during parsing\n");
    return NULL;
  }
  return python_edges_core(obj);
}

PyObject *python_oo_edges(PyObject *obj, PyObject *args, PyObject *kwargs)
{
  char *kwlist[] = {NULL};
  if (!PyArg_ParseTupleAndKeywords(args, kwargs, "", kwlist)) {
    PyErr_SetString(PyExc_TypeError, "error during parsing\n");
    return NULL;
  }
  return python_edges_core(obj);
}

PyObject *python_faces_core(PyObject *obj, bool tessellate)
{
  PyObject *dummydict = nullptr;
  PyTypeObject *type = PyOpenSCADObjectType(obj);
  std::shared_ptr<AbstractNode> child = PyOpenSCADObjectToNodeMulti(obj, &dummydict);
  auto dummydict_owner = py_owned(dummydict);
  if (child == NULL) return propagate_or_typeerror("Invalid type for  Object in faces \n");

  Tree tree(child, "");
  GeometryEvaluator geomevaluator(tree);
  std::shared_ptr<const Geometry> geom = geomevaluator.evaluateGeometry(*tree.root(), true);
  std::shared_ptr<const PolySet> ps = PolySetUtils::getGeometryAsPolySet(geom);

  if (ps != nullptr) {
    const MergedFaces mf = merge_faces(ps, tessellate);
    ps = mf.ps;
    const PolygonIndices& inds = mf.inds;
    const std::vector<int>& face_parents = mf.face_parents;
    const std::vector<int>& face_id = mf.face_id;
    const int nextid = mf.count;
    int resultlen = 0, resultiter = 0;
    for (size_t i = 0; i < face_parents.size(); i++)
      if (face_parents[i] == -1) resultlen++;

    // Neighbors: faces sharing an edge, i.e. a pair of vertex indices.
    // Hole outlines count for their parent face.
    const auto& edge_faces = mf.edge_faces;
    std::vector<std::set<int>> face_neighbors(nextid);
    for (const auto& [edge, owners] : edge_faces) {
      for (int f1 : owners)
        for (int f2 : owners)
          if (f1 != f2) face_neighbors[f1].insert(f2);
    }

    PyObject *pyth_faces = PyList_New(resultlen);

    for (size_t j = 0; j < inds.size(); j++) {
      if (face_parents[j] != -1) continue;
      auto& face = inds[j];
      if (face.size() < 3) continue;
      Vector3d zdir = calcTriangleNormal(ps->vertices, face).head<3>().normalized();
      // calc center of face
      Vector3d ptmin, ptmax;
      for (size_t i = 0; i < face.size(); i++) {
        Vector3d pt = ps->vertices[face[i]];
        for (int k = 0; k < 3; k++) {
          if (i == 0 || pt[k] < ptmin[k]) ptmin[k] = pt[k];
          if (i == 0 || pt[k] > ptmax[k]) ptmax[k] = pt[k];
        }
      }
      Vector3d pt =
        Vector3d((ptmin[0] + ptmax[0]) / 2.0, (ptmin[1] + ptmax[1]) / 2.0, (ptmin[2] + ptmax[2]) / 2.0);
      // The bounding box center is only on the face plane for axis-aligned
      // faces. Project it onto the plane, otherwise the face (whose local z
      // is dropped below) and its frame are offset along the normal.
      pt -= zdir * zdir.dot(pt - ps->vertices[face[0]]);
      // Use the area centroid of the face (holes subtracted) as origin. It is
      // on the plane and does not depend on how the face lies in space.
      // The projected bounding box center stays as fallback for degenerate faces.
      {
        const Vector3d& base = ps->vertices[face[0]];
        auto loop_moments = [&](const IndexedFace& loop, double& area, Vector3d& moment) {
          area = 0;
          moment = Vector3d(0, 0, 0);
          // fan from `base` over all edges, so it also works for hole loops
          for (size_t i = 0; i < loop.size(); i++) {
            const Vector3d& p1 = ps->vertices[loop[i]];
            const Vector3d& p2 = ps->vertices[loop[(i + 1) % loop.size()]];
            const double a = 0.5 * zdir.dot((p1 - base).cross(p2 - base));
            area += a;
            moment += a * (base + p1 + p2) / 3.0;
          }
        };
        double area, outer_area;
        Vector3d moment, outer_moment;
        loop_moments(face, outer_area, outer_moment);
        area = outer_area;
        moment = outer_moment;
        for (size_t k = 0; k < inds.size(); k++) {
          if (face_parents[k] != (int)j) continue;
          double hole_area;
          Vector3d hole_moment;
          loop_moments(inds[k], hole_area, hole_moment);
          // holes must subtract, whatever their winding
          if ((hole_area > 0) == (outer_area > 0)) {
            hole_area = -hole_area;
            hole_moment = -hole_moment;
          }
          area += hole_area;
          moment += hole_moment;
        }
        if (std::abs(area) > 1e-12) {
          const Vector3d centroid = moment / area;
          pt = centroid - zdir * zdir.dot(centroid - base);
        }
      }
      Vector3d xdir = ps->vertices[face[1]] - ps->vertices[face[0]];
      xdir = (xdir - zdir * zdir.dot(xdir)).normalized();  // keep the frame orthonormal
      Vector3d ydir = zdir.cross(xdir);

      Matrix4d mat;
      mat << xdir[0], ydir[0], zdir[0], pt[0], xdir[1], ydir[1], zdir[1], pt[1], xdir[2], ydir[2],
        zdir[2], pt[2], 0, 0, 0, 1;

      Matrix4d invmat = mat.inverse();

      DECLARE_INSTANCE();
      auto poly = std::make_shared<PolygonNode>(instance, CurveDiscretizer(3));
      std::vector<size_t> path;
      for (size_t i = 0; i < face.size(); i++) {
        Vector3d pt = ps->vertices[face[i]];
        Vector4d pt4(pt[0], pt[1], pt[2], 1);
        pt4 = invmat * pt4;
        path.push_back(poly->points.size());
        Vector3d pt3 = pt4.head<3>();
        pt3[2] = 0;  // no radius
        poly->points.push_back(pt3);
      }

      // xdir should be parallel to the longest edge
      int n = poly->points.size();
      Vector3d maxline(0, 0, 0);
      for (int i = 0; i < n; i++) {
        Vector3d line = poly->points[(i + 1) % n] - poly->points[i];
        if (line.norm() > maxline.norm()) maxline = line;
      }
      double arcshift = atan2(maxline[1], maxline[0]);
      Vector3d newpt(0, 0, 0);
      for (auto& pt : poly->points) {
        newpt[0] = pt[0] * cos(-arcshift) - pt[1] * sin(-arcshift);
        newpt[1] = pt[0] * sin(-arcshift) + pt[1] * cos(-arcshift);
        pt = newpt;
      }

      poly->paths.push_back(path);

      // check if there are holes
      for (size_t k = 0; k < inds.size(); k++) {
        if ((size_t)face_parents[k] == j) {
          auto& hole = inds[k];

          std::vector<size_t> path;
          for (size_t i = 0; i < hole.size(); i++) {
            Vector3d pt = ps->vertices[hole[i]];
            Vector4d pt4(pt[0], pt[1], pt[2], 1);
            pt4 = invmat * pt4;
            path.push_back(poly->points.size());
            Vector3d pt3 = pt4.head<3>();
            newpt[0] = pt3[0] * cos(-arcshift) - pt3[1] * sin(-arcshift);
            newpt[1] = pt3[0] * sin(-arcshift) + pt3[1] * cos(-arcshift);
            poly->points.push_back(newpt);
          }
          poly->paths.push_back(path);
        }
      }
      {
        DECLARE_INSTANCE();
        auto mult = std::make_shared<TransformNode>(instance, "multmatrix");
        // mat um arcshift drehen
        Vector3d xvec(mat(0, 0), mat(1, 0), mat(2, 0));
        Vector3d yvec(mat(0, 1), mat(1, 1), mat(2, 1));

        // rotate xvec
        mat(0, 0) = xvec[0] * cos(arcshift) + yvec[0] * sin(arcshift);
        mat(1, 0) = xvec[1] * cos(arcshift) + yvec[1] * sin(arcshift);
        mat(2, 0) = xvec[2] * cos(arcshift) + yvec[2] * sin(arcshift);

        // rotate yvec
        mat(0, 1) = yvec[0] * cos(arcshift) - xvec[0] * sin(arcshift);
        mat(1, 1) = yvec[1] * cos(arcshift) - xvec[1] * sin(arcshift);
        mat(2, 1) = yvec[2] * cos(arcshift) - xvec[2] * sin(arcshift);

        mult->matrix = mat;
        mult->children.push_back(poly);

        PyObject *pyth_face = PyOpenSCADObjectFromNode(type, mult);
        // plain ints, so they are carried along unchanged by transformations
        PyObject *facedict = ((PyOpenSCADObject *)pyth_face)->dict;
        PyObject *pyid = PyLong_FromLong(face_id[j]);
        PyDict_SetItemString(facedict, "face_id", pyid);
        Py_DECREF(pyid);
        PyObject *pyneighbors = PyList_New(0);
        for (int nb : face_neighbors[face_id[j]]) {
          PyObject *pynb = PyLong_FromLong(nb);
          PyList_Append(pyneighbors, pynb);
          Py_DECREF(pynb);
        }
        PyDict_SetItemString(facedict, "neighbors", pyneighbors);
        Py_DECREF(pyneighbors);
        PyList_SetItem(pyth_faces, resultiter++, pyth_face);
      }
    }
    // drop slots of skipped degenerate faces, they must not stay NULL
    if (resultiter < resultlen) PyList_SetSlice(pyth_faces, resultiter, resultlen, nullptr);
    return python_wrap_list_as(pyth_faces, "FrameList");
  }
  Py_RETURN_NONE;
}

PyObject *python_faces(PyObject *self, PyObject *args, PyObject *kwargs)
{
  char *kwlist[] = {"obj", "triangulate", NULL};
  PyObject *obj = NULL;
  PyObject *tess = NULL;
  if (!PyArg_ParseTupleAndKeywords(args, kwargs, "O|O", kwlist, &obj, &tess)) {
    PyErr_SetString(PyExc_TypeError, "error during parsing\n");
    return NULL;
  }
  return python_faces_core(obj, tess == Py_True);
}

PyObject *python_oo_faces(PyObject *obj, PyObject *args, PyObject *kwargs)
{
  char *kwlist[] = {"triangulate", NULL};
  PyObject *tess = NULL;
  if (!PyArg_ParseTupleAndKeywords(args, kwargs, "|O", kwlist, &tess)) {
    PyErr_SetString(PyExc_TypeError, "error during parsing\n");
    return NULL;
  }
  return python_faces_core(obj, tess == Py_True);
}

PyObject *python_children_core(PyObject *obj)
{
  PyObject *dummydict = nullptr;
  auto solid = PyOpenSCADObjectToNode(obj, &dummydict);
  auto dummydict_owner = py_owned(dummydict);
  PyTypeObject *type = PyOpenSCADObjectType(obj);
  if (solid == nullptr) {
    PyErr_SetString(PyExc_TypeError, "not a solid\n");
    return NULL;
  }
  int n = solid->children.size();
  PyObject *result = PyTuple_New(n);
  for (int i = 0; i < n; i++) {
    PyTuple_SetItem(result, i, PyOpenSCADObjectFromNode(type, solid->children[i]));
  }
  return result;
}

PyObject *python_children(PyObject *self, PyObject *args, PyObject *kwargs)
{
  char *kwlist[] = {"obj", NULL};
  PyObject *obj = NULL;
  if (!PyArg_ParseTupleAndKeywords(args, kwargs, "O", kwlist, &obj)) {
    PyErr_SetString(PyExc_TypeError, "error during parsing\n");
    return NULL;
  }
  return python_children_core(obj);
}

PyObject *python_oo_children(PyObject *obj, PyObject *args, PyObject *kwargs)
{
  char *kwlist[] = {NULL};
  if (!PyArg_ParseTupleAndKeywords(args, kwargs, "", kwlist)) {
    PyErr_SetString(PyExc_TypeError, "error during parsing\n");
    return NULL;
  }
  return python_children_core(obj);
}
