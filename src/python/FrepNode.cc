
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

#include "FrepNode.h"
#ifdef ENABLE_PYTHON
#include "pydata.h"
#endif

#include "module.h"
#include "ModuleInstantiation.h"
#include "Children.h"
#include "Parameters.h"
#include "printutils.h"
#include "io/fileutils.h"
#include "Builtins.h"
#include "handle_dep.h"
#include "PolySetBuilder.h"
#include "PolySetUtils.h"

#include <cmath>
#include <cstring>
#include <sstream>

#include "libfive/render/brep/dc/dc_mesher.hpp"
#include "libfive/render/brep/dc/dc_worker_pool.hpp"
#include "libfive/render/brep/region.hpp"
#include "libfive/render/brep/mesh.hpp"
#include "libfive.h"

using namespace libfive;

std::unique_ptr<const Geometry> FrepNode::createGeometry() const
{
  PolySetBuilder builder(0, 0, 3, true);

#ifdef ENABLE_PYTHON
  PyObject *exp = this->expression;
  if (exp == NULL) return std::unique_ptr<PolySet>();

  if (exp->ob_type == &PyDataType) {
    std::vector<Tree *> tree = PyDataObjectToTree(exp);
    // Use libfive C API on all platforms to avoid heap allocation mismatches.
    // Mesh::render() allocates using Eigen's aligned_allocator, but the
    // unique_ptr destructor would run here with a potentially different
    // allocator, causing crashes. The C API handles all allocation and
    // deallocation inside the libfive library.
    libfive_region3 reg = {{(float)this->x1, (float)this->x2},
                           {(float)this->y1, (float)this->y2},
                           {(float)this->z1, (float)this->z2}};
    libfive_tree lt = tree[0]->get();
    libfive_mesh *mesh = libfive_tree_render_mesh_st(lt, reg, (float)this->res);
    if (mesh != nullptr) {
      for (uint32_t ti = 0; ti < mesh->tri_count; ti++) {
        builder.beginPolygon(3);
        uint32_t indices[3] = {mesh->tris[ti].a, mesh->tris[ti].b, mesh->tris[ti].c};
        for (int i = 0; i < 3; i++) {
          builder.addVertex(builder.vertexIndex(
            Vector3d(mesh->verts[indices[i]].x, mesh->verts[indices[i]].y, mesh->verts[indices[i]].z)));
        }
      }
      libfive_mesh_delete(mesh);
    }
  } else if (exp->ob_type == &PyFunction_Type) {
    printf("Python Function!\n");
  } else {
    printf("xxx\n");
  }
#endif
  auto p = builder.build();
  return p;
}

std::string FrepNode::toString() const
{
  // This string is the geometry cache key: it must contain everything that
  // affects the mesh, i.e. the expression, the bounding box and res.
  std::vector<Tree *> tv = PyDataObjectToTree(this->expression);
  std::ostringstream stream;
  stream.precision(17);
  stream << "sdf( ";
  for (int i = 0; i < tv.size(); i++) stream << *(tv[i]);
  stream << ", min = [" << x1 << ", " << y1 << ", " << z1 << "]";
  stream << ", max = [" << x2 << ", " << y2 << ", " << z2 << "]";
  stream << ", res = " << res << ")";
  return stream.str();
}

// Libfive oracle backed by MeshSdf (exact signed distance of a triangle mesh)

OpenSCADOracle::OpenSCADOracle(std::shared_ptr<const MeshSdf> sdf) : sdf(std::move(sdf))
{
}

void OpenSCADOracle::evalInterval(libfive::Interval& out)
{
  // An exact SDF is 1-Lipschitz: within the box it differs from the value at
  // the center by at most half the box diagonal. This lets libfive discard
  // empty and full regions instead of subdividing everywhere.
  const Eigen::Vector3d lo = lower.cast<double>();
  const Eigen::Vector3d hi = upper.cast<double>();
  const Eigen::Vector3d center = 0.5 * (lo + hi);
  const double radius = 0.5 * (hi - lo).norm();
  const auto r = sdf->query(center, hint);
  hint = r.triangle;
  // small margin against float rounding
  const double margin = 1e-5 * (radius + std::abs(r.distance)) + 1e-7;
  out = {(float)(r.distance - radius - margin), (float)(r.distance + radius + margin)};
}

void OpenSCADOracle::evalPoint(float& out, size_t index)
{
  const auto r = sdf->query(points.col(index).cast<double>(), hint);
  hint = r.triangle;
  out = (float)r.distance;
}

void OpenSCADOracle::checkAmbiguous(
  Eigen::Block<Eigen::Array<bool, 1, LIBFIVE_EVAL_ARRAY_SIZE>, 1, Eigen::Dynamic> /* out */)
{
}

void OpenSCADOracle::evalDerivs(Eigen::Block<Eigen::Array<float, 3, Eigen::Dynamic>, 3, 1, true> out,
                                size_t index)
{
  // analytic gradient, no finite differences (those break down in float)
  const auto r = sdf->query(points.col(index).cast<double>(), hint);
  hint = r.triangle;
  out = r.gradient.cast<float>().array();
}

void OpenSCADOracle::evalFeatures(boost::container::small_vector<libfive::Feature, 4>& out)
{
  const auto r = sdf->query(points.col(0).cast<double>(), hint);
  hint = r.triangle;
  out.push_back(libfive::Feature(Eigen::Vector3f(r.gradient.cast<float>())));
}

#ifdef ENABLE_PYTHON
PyObject *ifrep(const std::shared_ptr<const PolySet>& ps)
{
  if (!ps || ps->isEmpty() || ps->getDimension() != 3) {
    PyErr_SetString(PyExc_ValueError, "ifrep(): object has no 3D mesh geometry");
    return nullptr;
  }

  std::unique_ptr<PolySet> tessellated;
  const PolySet *tri = ps.get();
  if (!ps->isTriangular()) {
    tessellated = PolySetUtils::tessellate_faces(*ps);
    tri = tessellated.get();
  }

  std::vector<std::array<int, 3>> triangles;
  triangles.reserve(tri->indices.size());
  for (const auto& face : tri->indices) {
    if (face.size() == 3) triangles.push_back({face[0], face[1], face[2]});
  }

  auto sdf = std::make_shared<const MeshSdf>(tri->vertices, triangles);
  if (sdf->empty()) {
    PyErr_SetString(PyExc_ValueError, "ifrep(): mesh has no non-degenerate triangles");
    return nullptr;
  }

  std::vector<libfive::Tree *> oc;
  Tree t = libfive::Tree(std::unique_ptr<OracleClause>(new OpenSCADOracleClause(sdf)));
  oc.push_back(new Tree(t));
  return PyDataObjectFromTree(&PyDataType, oc);
}
#endif
