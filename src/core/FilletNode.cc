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

#include "FilletNode.h"
#include "module.h"
#include "ModuleInstantiation.h"
#include "Children.h"
#include "Parameters.h"
#include "src/utils/printutils.h"
#include "io/fileutils.h"
#include "Builtins.h"
#include "handle_dep.h"
#include "src/geometry/PolySetBuilder.h"

#include <algorithm>
#include <map>
#include <set>
#include <cmath>
#include <sstream>

#include <src/geometry/PolySetUtils.h>
#include <src/core/Tree.h>
#include <src/geometry/GeometryEvaluator.h>
#include <boost/functional/hash.hpp>
#include <src/utils/hash.h>
#include <src/geometry/PolySetUtils.h>

struct SearchReplace {
  int pol;
  int search;
  IndexedFace replace;
};

typedef std::vector<int> intList;

bool list_included(const std::vector<int>& list, int needle)
{
  for (size_t i = 0; i < list.size(); i++) {
    if (list[i] == needle) return true;
  }
  return false;
}
std::shared_ptr<const PolySet> childToPolySet(std::shared_ptr<AbstractNode> child)
{
  Tree tree(child, "");
  GeometryEvaluator geomevaluator(tree);
  std::shared_ptr<const Geometry> geom = geomevaluator.evaluateGeometry(*tree.root(), true);
  std::shared_ptr<const PolySet> ps;
  return PolySetUtils::getGeometryAsPolySet(geom);
}

// Credit: inphase Ryan Colyer
Vector3d Bezier(double t, Vector3d a, Vector3d b, Vector3d c)
{
  return (a * (1 - t) + b * t) * (1 - t) + (b * (1 - t) + c * t) * t;  // TODO improve
}

void bezier_patch(PolySetBuilder& builder, Vector3d center, Vector3d dir[3], int concave_1,
                  int concave_2, int concave_3, int N)
{
  if ((dir[1].cross(dir[0])).dot(dir[2]) < 0) {
    Vector3d tmp = dir[0];
    dir[0] = dir[1];
    dir[1] = tmp;
  }
  Vector3d xdir = dir[0].normalized();
  Vector3d ydir = dir[1].normalized();
  Vector3d zdir = dir[2].normalized();

  // zdir shall look upwards

  Matrix3d mat;
  mat << xdir[0], ydir[0], zdir[0], xdir[1], ydir[1], zdir[1], xdir[2], ydir[2], zdir[2];

  xdir = Vector3d(1, 0, 0) * dir[0].norm();
  ydir = Vector3d(0, 1, 0) * dir[1].norm();
  zdir = Vector3d(0, 0, 1) * dir[2].norm();

  // now use matrices to transform the vectors into std orientation
  //
  //  N = floor(N/2)*2 + 1;
  Vector3d pt;
  std::vector<Vector3d> points_xz;
  std::vector<Vector3d> points_yz;
  for (int i = 0; i < N; i++) {
    double t = (double)i / (double)(N - 1);
    points_xz.push_back(
      Bezier(t, xdir, xdir + zdir, zdir + 2 * (concave_1 + concave_2) * (xdir + ydir)));
    points_yz.push_back(
      Bezier(t, ydir, ydir + zdir, zdir + 2 * (concave_1 + concave_2) * (xdir + ydir)));
  }

  std::vector<int> points;
  for (int i = 0; i < N; i++) {
    if (i == N - 1) {
      pt = zdir + 2 * (concave_1 + concave_2) * (xdir + ydir);
      pt = mat * pt;
      points.push_back(builder.vertexIndex(pt + center));
    } else {
      int M = N - i;
      for (int j = 0; j < M; j++) {
        int k;
        if (concave_1 == 1 || concave_3 == 1) k = j;
        else k = M - 1 - j;
        double t2 = (double)k / (double)(M - 1);
        pt = Bezier(t2, points_xz[i], Vector3d(points_xz[i][0], points_yz[i][1], points_xz[i][2]),
                    points_yz[i]);
        pt = mat * pt;
        points.push_back(builder.vertexIndex(center + pt));
      }
    }
  }
  // total points = N*(N-1)/2
  int off = 0;
  for (int i = 0; i < N - 1; i++) {  // Zeile i, i-1
    int off_new = off + (N - i);
    for (int j = 0; j < N - i - 1; j++) {
      builder.appendPolygon({points[off + j], points[off + j + 1], points[off_new + j]});
      if (j < N - i - 2) {
        builder.appendPolygon({points[off + j + 1], points[off_new + j + 1], points[off_new + j]});
      }
    }
    off = off_new;
  }
}

void debug_pt(const char *msg, Vector3d pt)
{
  printf("%s %g/%g/%g\n", msg, pt[0], pt[1], pt[2]);
}

namespace {

struct FilletEdgePair {
  int facea = -1;
  int faceb = -1;
};

// Reject an edge collapse if it leaves an effectively zero-area face.
constexpr double COLLAPSED_FACE_MIN_RELATIVE_AREA = 1e-12;

bool validateFilletEdgePairs(const std::vector<IndexedFace>& indices, EdgeKey& failedEdge)
{
  std::unordered_map<EdgeKey, FilletEdgePair, boost::hash<EdgeKey>> edge_db;

  for (size_t faceIndex = 0; faceIndex < indices.size(); faceIndex++) {
    const auto& face = indices[faceIndex];
    int n = face.size();
    for (int pos = 0; pos < n; pos++) {
      int ind1 = face[pos];
      int ind2 = face[(pos + 1) % n];
      if (ind1 == ind2) continue;

      EdgeKey edge(ind1, ind2);
      auto edgeIt = edge_db.emplace(edge, FilletEdgePair{}).first;
      FilletEdgePair& value = edgeIt->second;
      if (ind2 > ind1) {
        if (value.facea != -1) {
          failedEdge = edge;
          return false;
        }
        value.facea = faceIndex;
      } else {
        if (value.faceb != -1) {
          failedEdge = edge;
          return false;
        }
        value.faceb = faceIndex;
      }
    }
  }

  for (const auto& edge : edge_db) {
    if (edge.second.facea == -1 || edge.second.faceb == -1) {
      failedEdge = edge.first;
      return false;
    }
  }
  return true;
}

bool validateCollapsedMesh(const std::vector<IndexedFace>& indices,
                           const std::vector<Vector3d>& vertices,
                           const std::vector<Vector4d>& referenceNormals)
{
  EdgeKey failedEdge;
  if (!validateFilletEdgePairs(indices, failedEdge) || indices.size() != referenceNormals.size()) {
    return false;
  }

  for (size_t faceIndex = 0; faceIndex < indices.size(); faceIndex++) {
    const auto& face = indices[faceIndex];
    if (face.size() < 3) return false;
    for (size_t i = 0; i < face.size(); i++) {
      for (size_t j = i + 1; j < face.size(); j++) {
        if (face[i] == face[j]) return false;
      }
    }

    Vector3d area = Vector3d::Zero();
    double maxEdgeSquared = 0;
    for (size_t i = 0; i < face.size(); i++) {
      const Vector3d& current = vertices[face[i]];
      const Vector3d& next = vertices[face[(i + 1) % face.size()]];
      area += current.cross(next);
      maxEdgeSquared = std::max(maxEdgeSquared, (next - current).squaredNorm());
    }
    if (!area.allFinite() || maxEdgeSquared == 0 ||
        area.squaredNorm() <= maxEdgeSquared * maxEdgeSquared * COLLAPSED_FACE_MIN_RELATIVE_AREA *
                                COLLAPSED_FACE_MIN_RELATIVE_AREA ||
        area.dot(referenceNormals[faceIndex].head<3>()) <= 0) {
      return false;
    }
  }
  return true;
}

}  // namespace

std::unique_ptr<const Geometry> createFilletInt(std::shared_ptr<const PolySet> ps,
                                                const FilletEdgeSelector& edge_sel, double r_, int bn,
                                                double minang, double min_edge_len)
{
  double cos_minang = cos(minang * 3.1415 / 180.0);
  std::vector<Vector4d> normals, newnormals;
  std::vector<int> faceParents;
  normals = calcTriangleNormals(ps->vertices, ps->indices);
  std::vector<IndexedFace> merged =
    mergeTriangles(ps->indices, normals, newnormals, faceParents, ps->vertices);

  EdgeKey failedEdge;
  if (!validateFilletEdgePairs(merged, failedEdge)) {
    LOG(message_group::Error,
        "fillet() cannot process the selected object: edge %1$d-%2$d is not shared by exactly two "
        "oppositely-oriented faces. This can happen when the fillet radius collides with nearby "
        "geometry; try reducing the fillet radius or applying fillet() before unioning adjacent solids.",
        failedEdge.ind1, failedEdge.ind2);
    return PolySet::createEmpty();
  }

  if (bn < 2) bn = 2;
  // Create vertex2face db
  auto vertices_copy = ps->vertices;

  bool improved = false;
  std::unordered_map<EdgeKey, EdgeVal, boost::hash<EdgeKey>> edge_db;
  std::vector<intList> polinds, polposs;

  std::vector<std::vector<int>> corner_rounds;
  // corner_rounds gets recomputed every iteration below, but welding
  // decisions must only ever look at which vertices were 3-way junctions
  // in the ORIGINAL, unwelded geometry -- otherwise a weld can make a
  // previously-normal (2-edge) vertex look like a 3-way junction on the
  // next iteration (because two chains now happen to meet there), which
  // cascades into welding large stretches of otherwise-fine geometry.
  // Vertex ids are stable across welds (we only ever remap ind2 -> ind1,
  // never renumber survivors), so indexing this frozen snapshot by
  // current ids remains valid on every iteration.
  std::vector<std::vector<int>> corner_rounds_frozen;
  bool corner_rounds_frozen_set = false;

  // ---------------------------------------------------------------------
  // Grow a tile when the fillet foot does not fit on it.
  //
  // At a seam vertex v with two seam edges, the fillet foot on the face that
  // holds both seam edges is the miter point at distance r from both. On a
  // finely tessellated surface (a sphere) that point easily lies outside the
  // tile, i.e. in the extension of the tile plane, floating above the real
  // surface. Then the tile edge the foot runs across is dissolved: the tile
  // is merged with its neighbour, and the foot point is folded over the
  // dissolved edge into the neighbour's plane so it stays on the surface.
  // Repeated until every foot fits. Only edges whose kink is below minang
  // (edges that would not get a fillet themselves) are dissolved, so real
  // feature edges stay. No vertex moves.
  // ---------------------------------------------------------------------
  struct Fold {
    int p, q;              // dissolved edge, p->q as seen from the growing polygon
    Vector3d nNear, nFar;  // tile normals on the near / far side of it
  };
  std::vector<std::vector<Fold>> foldsOf;              // per merged polygon, in merge order
  std::vector<Vector3d> baseNormal;                    // normal of the tile a polygon started as
  std::map<std::pair<int, int>, Vector3d> edgeNormal;  // directed edge -> normal of its tile
  bool dissolving = false;
  std::set<std::pair<int, int>> frozen_sel;  // fillet edges chosen before reshaping
  std::set<int> seam_two_faces;              // seam vertices left with 2 faces by growAcross
  const double cos_maxgrow = cos(60.0 * M_PI / 180.0);
  const double cos_seamgrow =
    cos(15.0 * M_PI / 180.0);  // max kink of a facet edge dissolved at a seam vertex

  // Seam vertices: a vertex is selected when at least one selected edge
  // touches it. The reshaping passes below reason about these vertices.
  std::vector<bool> corner_selected(ps->vertices.size(), true);
  auto isSelected = [&](int v) {
    return v >= 0 && v < static_cast<int>(corner_selected.size()) && corner_selected[v];
  };
  // Is edge a-b a fillet edge (a seam edge)? Without a selector every edge
  // is; otherwise the selector decides, cached per edge. Edges that only
  // appear while the mesh is reshaped (welds, collapses) are asked for
  // lazily. Both corners must still be selected, so a vertex dropped by a
  // collapse takes its edges with it.
  std::unordered_map<EdgeKey, bool, boost::hash<EdgeKey>> edge_sel_cache;
  auto edgeSelected = [&](int a, int b) -> bool {
    if (a == b || !isSelected(a) || !isSelected(b)) return false;
    if (!edge_sel) return true;
    const EdgeKey key(a, b);
    auto it = edge_sel_cache.find(key);
    if (it != edge_sel_cache.end()) return it->second;
    const bool sel = edge_sel(key.ind1, key.ind2);
    edge_sel_cache.emplace(key, sel);
    return sel;
  };
  if (edge_sel) {
    std::vector<bool> derived(ps->vertices.size(), false);
    for (const auto& f : merged) {
      const int n = f.size();
      for (int j = 0; j < n; j++) {
        const int a = f[j], b = f[(j + 1) % n];
        if (edgeSelected(a, b)) derived[a] = derived[b] = true;
      }
    }
    corner_selected = std::move(derived);
  }
  auto outerOf = [&](int fi) { return faceParents[fi] >= 0 ? faceParents[fi] : fi; };
  // Explicit return types: returning `calcTriangleNormal(...).head<3>()` from
  // an auto lambda would hand out an Eigen view into a destroyed temporary.
  auto polyNormal = [&](const IndexedFace& f) -> Vector3d {
    const Vector4d n = calcTriangleNormal(vertices_copy, f);
    return n.head<3>();
  };
  auto normalOfEdge = [&](int fi, int u, int w) -> Vector3d {
    auto it = edgeNormal.find({u, w});
    if (it != edgeNormal.end()) return it->second;
    return polyNormal(merged[fi]);  // polygon not merged yet: it is one tile
  };
  auto baseNormalOf = [&](int fi) -> Vector3d {
    if (fi < static_cast<int>(baseNormal.size())) return baseNormal[fi];
    return polyNormal(merged[fi]);
  };

  // Fold point m (computed in the plane with normal nStart, starting at
  // seam vertex v) over the dissolved edges of polygon fi it runs across.
  auto applyFolds = [&](int fi, Vector3d from, Vector3d m, Vector3d ncur) {
    if (fi >= static_cast<int>(foldsOf.size())) return m;
    const auto& folds = foldsOf[fi];
    for (size_t guard = 0; guard <= folds.size(); guard++) {
      bool folded = false;
      for (const auto& f : folds) {
        if (ncur.dot(f.nNear) < 1 - 1e-6) continue;  // not in the plane we are in
        const Vector3d P = vertices_copy[f.p], axis = (vertices_copy[f.q] - P);
        const double alen = axis.norm();
        if (alen < 1e-12) continue;
        const Vector3d ax = axis / alen;
        // does from->m cross the edge segment p-q (in the current plane)?
        const double s_from = ax.cross(from - P).dot(ncur), s_m = ax.cross(m - P).dot(ncur);
        if (!(s_from >= -1e-12 && s_m < 0)) continue;
        const double t = s_from / (s_from - s_m);
        const Vector3d x = from + (m - from) * t;
        const double along = (x - P).dot(ax);
        if (along < -1e-9 || along > alen + 1e-9) continue;
        // rotate the part beyond the edge into the far tile's plane
        const double ang = atan2(ncur.cross(f.nFar).dot(ax), ncur.dot(f.nFar));
        m = x + Eigen::AngleAxisd(ang, ax) * (m - x);
        from = x;
        ncur = f.nFar;
        folded = true;
        break;
      }
      if (!folded) break;
    }
    return m;
  };

  // Is m inside the outer boundary of polygon fi (projected on its plane)?
  // If not, return the boundary edge (p->q) that from->m leaves through.
  // A foot counts as inside only with a small clearance to the boundary: a
  // foot sitting on (or just past) a boundary vertex would make the hole
  // touch the outer loop and the tessellation fold over.
  const double foot_margin = 0.02 * std::fabs(r_);
  auto footOutside = [&](int fi, const Vector3d& from, const Vector3d& m, int& ep, int& eq) {
    const auto& f = merged[fi];
    const int n = f.size();
    const Vector3d nn = polyNormal(f).normalized();
    const Vector3d ax =
      (std::fabs(nn[0]) < 0.9 ? Vector3d(1, 0, 0) : Vector3d(0, 1, 0)).cross(nn).normalized();
    const Vector3d ay = nn.cross(ax);
    auto P2 = [&](const Vector3d& x) { return Vector2d(x.dot(ax), x.dot(ay)); };
    const Vector2d pm = P2(m), pf = P2(from);
    bool inside = false;
    for (int i = 0, j = n - 1; i < n; j = i++) {
      const Vector2d a = P2(vertices_copy[f[i]]), b = P2(vertices_copy[f[j]]);
      if ((a.y() > pm.y()) != (b.y() > pm.y()) &&
          pm.x() < (b.x() - a.x()) * (pm.y() - a.y()) / (b.y() - a.y()) + a.x())
        inside = !inside;
    }
    auto segDist = [](const Vector2d& a, const Vector2d& b, const Vector2d& x) {
      const Vector2d ab = b - a;
      const double t = std::clamp((x - a).dot(ab) / std::max(ab.squaredNorm(), 1e-30), 0.0, 1.0);
      return (a + ab * t - x).norm();
    };
    // Only plain tile edges matter here. Seam edges belong to the fillet
    // itself; where the seam runs back and forth (e.g. around letters) the
    // foot of one seam vertex may come close to or cross another part of the
    // seam, and the strips handle that as before.
    auto seamEdge = [&](int i) { return edgeSelected(f[i], f[(i + 1) % n]); };
    if (inside) {
      double dmin = 1e30;
      for (int i = 0; i < n; i++)
        if (!seamEdge(i))
          dmin = std::min(dmin, segDist(P2(vertices_copy[f[i]]), P2(vertices_copy[f[(i + 1) % n]]), pm));
      if (dmin >= foot_margin) return false;
    }
    auto cr = [](const Vector2d& a, const Vector2d& b, const Vector2d& c) {
      return (b - a).x() * (c - a).y() - (b - a).y() * (c - a).x();
    };
    double bestd = 1e30;
    ep = eq = -1;
    for (int i = 0; i < n; i++) {
      const int p = f[i], q = f[(i + 1) % n];
      const Vector2d a = P2(vertices_copy[p]), b = P2(vertices_copy[q]);
      if (cr(a, b, pf) * cr(a, b, pm) <= 0 && cr(pf, pm, a) * cr(pf, pm, b) <= 0) {
        if (seamEdge(i)) return false;  // leaves across the seam: not a tile problem
        ep = p;
        eq = q;
        return true;
      }
      if (seamEdge(i)) continue;
      // fallback: nearest edge to m
      const Vector2d ab = b - a;
      const double t = std::clamp((pm - a).dot(ab) / std::max(ab.squaredNorm(), 1e-30), 0.0, 1.0);
      const double d = (a + ab * t - pm).norm();
      if (d < bestd) {
        bestd = d;
        ep = p;
        eq = q;
      }
    }
    return ep >= 0;
  };

  // Merge polygon G into F across their common edge e->w (F holds e->w, G
  // holds w->e); they must share no other vertex.
  auto mergeAcross = [](const IndexedFace& F, const IndexedFace& G, int e, IndexedFace& out) {
    const int nf = F.size(), ng = G.size();
    int jf = -1, jg = -1;
    for (int i = 0; i < nf; i++)
      if (F[i] == e) jf = i;
    for (int i = 0; i < ng; i++)
      if (G[i] == e) jg = i;
    if (jf < 0 || jg < 0) return false;
    const int w = F[(jf + 1) % nf];
    if (G[(jg + ng - 1) % ng] != w) return false;
    int shared = 0;
    for (int a : F)
      if (std::find(G.begin(), G.end(), a) != G.end()) shared++;
    if (shared != 2) return false;
    out.clear();
    for (int i = 0; i < nf; i++) out.push_back(F[(jf + 1 + i) % nf]);  // w ... e
    for (int i = 1; i < ng - 1; i++) out.push_back(G[(jg + i) % ng]);  // after e, before w
    return true;
  };

  // Once the surface is being reshaped, remember the original tile normals
  // and the folds per polygon (see growAcross / removeVertex).
  auto startDissolving = [&]() {
    if (dissolving) return;
    for (const auto& e : edge_db)
      if (e.second.sel == 1)
        frozen_sel.insert({std::min(e.first.ind1, e.first.ind2), std::max(e.first.ind1, e.first.ind2)});
    dissolving = true;
    for (size_t i = 0; i < merged.size(); i++)  // tile normal of every edge, before polygons grow
      for (size_t j = 0; j < merged[i].size(); j++)
        edgeNormal.emplace(std::make_pair(merged[i][j], merged[i][(j + 1) % merged[i].size()]),
                           polyNormal(merged[i]));
    foldsOf.assign(merged.size(), {});
    baseNormal.clear();
    for (const auto& f : merged) baseNormal.push_back(polyNormal(f));
  };

  // Merge the neighbour across edge p->q into polygon fi.
  auto growAcross = [&](int fi, int p, int q, const std::vector<bool>& has_hole) {
    int ni = -1;
    for (size_t k = 0; k < polinds[q].size(); k++) {
      const int gi = polinds[q][k];
      const auto& g = merged[gi];
      const int n = g.size(), j = polposs[q][k];
      if (g[(j + 1) % n] == p) ni = gi;
    }
    if (ni < 0 || ni == fi || faceParents[ni] != -1 || has_hole[ni]) return false;
    const Vector3d nNear = normalOfEdge(fi, p, q), nFar = normalOfEdge(ni, q, p);
    if (nNear.normalized().dot(nFar.normalized()) < cos_minang) return false;  // feature edge
    if (nFar.normalized().dot(baseNormalOf(fi).normalized()) < cos_maxgrow) return false;
    // Across a plain tile edge only plain surface tiles get swallowed. If the
    // dissolved edge starts at a seam vertex (the seam crossing a facet edge
    // of a curved wall), the far facet naturally carries the continuation of
    // the seam; its seam vertices keep their faces (mergeAcross shares only
    // p and q) and are checked below.
    if (!isSelected(p) && !isSelected(q)) {
      for (int vtx : merged[ni])
        if (isSelected(vtx)) return false;
    } else {
      // Only facet edges of a curved wall or tile edges of a smooth surface
      // (up to 15 degrees): beyond that the merged face is too bent for one
      // miter.
      const double kd = nNear.normalized().dot(nFar.normalized());
      if (kd < cos_seamgrow) return false;
    }
    // A plain end left in two faces would be a pass-through vertex between
    // two non-planar polygons; both may then tessellate the same sliver.
    for (int u : {p, q})
      if (!isSelected(u) && polinds[u].size() < 4) return false;
    IndexedFace grown;
    if (!mergeAcross(merged[fi], merged[ni], p, grown)) return false;
    // The dissolved edge may end at a seam vertex u, typically where the
    // seam crosses a facet edge of a curved wall and the boolean left two
    // seam vertices right next to each other. u then keeps two faces; that
    // is fine if both hold both of its seam edges - a plain point on the
    // seam, mitered on both sides. Other seam vertices of the swallowed
    // face keep their faces (mergeAcross shares only p and q).
    auto seamOk = [&](int u, const IndexedFace& f) {
      const int n = f.size();
      for (int j = 0; j < n; j++)
        if (f[j] == u)
          return list_included(corner_rounds[u], f[(j + 1) % n]) &&
                 list_included(corner_rounds[u], f[(j + n - 1) % n]);
      return false;
    };
    for (int u : {p, q}) {
      if (!isSelected(u)) continue;
      if (polinds[u].size() != 3 || corner_rounds[u].size() != 2) return false;
      int third = -1;
      for (int gi : polinds[u])
        if (gi != fi && gi != ni) third = gi;
      if (third < 0 || !seamOk(u, grown) || !seamOk(u, merged[third])) return false;
    }
    std::vector<int> new_two;
    for (int u : {p, q})
      if (isSelected(u)) new_two.push_back(u);

    startDissolving();
    for (int k : {fi, ni}) {
      const auto& f = merged[k];
      for (size_t j = 0; j < f.size(); j++)
        edgeNormal.emplace(std::make_pair(f[j], f[(j + 1) % f.size()]),
                           normalOfEdge(k, f[j], f[(j + 1) % f.size()]));
    }
    std::vector<Fold> folds = foldsOf[fi];
    folds.insert(folds.end(), foldsOf[ni].begin(), foldsOf[ni].end());
    folds.push_back({p, q, nNear.normalized(), nFar.normalized()});

    std::vector<IndexedFace> new_merged;
    std::vector<int> new_parents;
    std::vector<std::vector<Fold>> new_folds;
    std::vector<Vector3d> new_base;
    std::vector<int> old_to_new(merged.size(), -1);
    for (size_t i = 0; i < merged.size(); i++) {
      if ((int)i == ni) continue;
      old_to_new[i] = new_merged.size();
      new_merged.push_back((int)i == fi ? grown : merged[i]);
      new_folds.push_back((int)i == fi ? folds : foldsOf[i]);
      new_base.push_back(baseNormal[i]);
    }
    for (size_t i = 0; i < merged.size(); i++) {
      if ((int)i == ni) continue;
      new_parents.push_back(faceParents[i] >= 0 ? old_to_new[faceParents[i]] : -1);
    }
    EdgeKey failed;
    if (!validateFilletEdgePairs(new_merged, failed)) return false;
    merged = std::move(new_merged);
    faceParents = std::move(new_parents);
    foldsOf = std::move(new_folds);
    baseNormal = std::move(new_base);
    newnormals = calcTriangleNormals(vertices_copy, merged);
    for (int u : new_two) seam_two_faces.insert(u);
    return true;
  };

  // Remove vertex x from a (nearly flat) surface. Used where a fillet
  // boundary runs into a tile corner: merging tiles can turn x into a
  // pass-through vertex but never get it off the boundary, so x itself goes.
  // The polygons around x are replaced by their joint boundary without x:
  //  - split_from = v: split along the diagonal from seam vertex v to the
  //    boundary vertex straight ahead, so v keeps its two faces and gets a
  //    long edge for the fillet boundary to run along;
  //  - keep_face >= 0: everything becomes one polygon that keeps that face's
  //    index (and its holes, i.e. a fillet foot ring).
  // Every seam vertex on the boundary must keep its number of faces. The
  // surface changes by at most the sagitta of the removed corner, which is
  // why x must be nearly flat (FLAT_DEG).
  constexpr double FLAT_DEG = 5.0;
  const double cos_flat = cos(FLAT_DEG * M_PI / 180.0);
  // right next to the seam the removal moves the surface only within a
  // fraction of r; thin sliver tiles there have imprecise normals
  const double cos_flat_near = cos(15.0 * M_PI / 180.0);
  auto removeVertex = [&](int x, int split_from, int keep_face, const std::vector<bool>& has_hole) {
    // a pass-through vertex (two faces) may go as well, when splitting
    if (isSelected(x) || polinds[x].size() < (split_from >= 0 ? 2u : 3u)) return false;
    const auto& star = polinds[x];
    const bool near_seam =
      split_from >= 0 && (vertices_copy[x] - vertices_copy[split_from]).norm() < 0.25 * std::fabs(r_);
    std::map<int, int> outFace, inFace;  // neighbour w -> face holding x->w / w->x
    Vector3d navg(0, 0, 0);
    std::vector<Vector3d> nstar;
    for (size_t k = 0; k < star.size(); k++) {
      const int fi = star[k];
      if (faceParents[fi] != -1) return false;
      if (has_hole[fi] && fi != keep_face) return false;
      const auto& f = merged[fi];
      const int n = f.size(), j = polposs[x][k];
      outFace[f[(j + 1) % n]] = fi;
      inFace[f[(j + n - 1) % n]] = fi;
      // x right next to the seam vertex (a tile corner the seam just
      // misses): its removal changes the surface only there, so judge the
      // flatness by the tile normals at x. Otherwise by the polygons, which
      // are what gets re-split.
      if (near_seam) {
        nstar.push_back(normalOfEdge(fi, x, f[(j + 1) % n]).normalized());
        nstar.push_back(normalOfEdge(fi, f[(j + n - 1) % n], x).normalized());
      } else {
        nstar.push_back(polyNormal(f).normalized());
      }
      navg += polyNormal(f).normalized();
    }
    if (outFace.size() != star.size() || inFace.size() != star.size()) return false;
    for (size_t i = 0; i < nstar.size(); i++)
      for (size_t j = i + 1; j < nstar.size(); j++)
        if (nstar[i].dot(nstar[j]) < (near_seam ? cos_flat_near : cos_flat)) return false;
    navg.normalize();
    if (keep_face >= 0 && !list_included(std::vector<int>(star.begin(), star.end()), keep_face))
      return false;

    // boundary of the star without x, walking the faces around x
    auto chainOf = [&](int fi) {
      const auto& f = merged[fi];
      const int n = f.size();
      int j = 0;
      while (f[j] != x) j++;
      std::vector<int> c;
      for (int i = 1; i < n; i++) c.push_back(f[(j + i) % n]);
      return c;  // from out-neighbour to in-neighbour of x
    };
    std::vector<int> ring = chainOf(star[0]);
    std::vector<int> order{star[0]};
    for (size_t guard = 0; guard < star.size(); guard++) {
      auto it = outFace.find(ring.back());  // face holding x -> (end of ring)
      if (it == outFace.end()) return false;
      if (it->second == star[0]) break;
      const auto c = chainOf(it->second);
      ring.insert(ring.end(), c.begin() + 1, c.end());
      order.push_back(it->second);
    }
    if (order.size() != star.size()) return false;
    if (ring.size() > 1 && ring.front() == ring.back()) ring.pop_back();
    {
      std::vector<int> sorted_ring = ring;
      std::sort(sorted_ring.begin(), sorted_ring.end());
      if (std::adjacent_find(sorted_ring.begin(), sorted_ring.end()) != sorted_ring.end()) return false;
    }

    std::vector<IndexedFace> pieces;
    std::set<int> cut_far;  // distant seam vertices left with one face less
    const int nr = ring.size();
    auto facesWith = [&](int u) {
      int c = 0;
      for (int fi : star)
        if (std::find(merged[fi].begin(), merged[fi].end(), u) != merged[fi].end()) c++;
      return c;
    };
    if (split_from >= 0) {
      // Every seam vertex on the ring that sits in two of the faces (v, and
      // e.g. a second seam vertex where the seam cuts off the tile corner)
      // gets a diagonal to the same plain vertex w straight ahead of v: a
      // fan from w, so all of them keep two faces.
      int iv = -1;
      std::vector<int> cut;  // ring indices of seam vertices needing two faces
      for (int i = 0; i < nr; i++) {
        if (ring[i] == split_from) iv = i;
        if (isSelected(ring[i]) && facesWith(ring[i]) >= 2) cut.push_back(i);
      }
      if (iv < 0 || nr < 4 || !list_included(cut, iv)) return false;
      // straight ahead: away from the seam, perpendicular to it (a skewed
      // diagonal would become a skewed fillet boundary)
      Vector3d ahead = vertices_copy[x] - vertices_copy[split_from];
      if (corner_rounds.size() > (size_t)split_from && corner_rounds[split_from].size() == 2) {
        const Vector3d t =
          (vertices_copy[corner_rounds[split_from][1]] - vertices_copy[corner_rounds[split_from][0]])
            .normalized();
        const Vector3d perp = ahead - ahead.dot(t) * t;
        if (perp.norm() > 0.2 * ahead.norm()) ahead = perp;
      }
      ahead.normalize();
      int iw = -1;
      double best = -2;
      for (int i = 0; i < nr; i++) {
        // the diagonals must end at a plain vertex: towards another seam
        // vertex they would bridge two parts of the seam (e.g. across the
        // gap between two letter strokes) and their fillets would overlap
        if (isSelected(ring[i])) continue;
        bool adjacent = false;
        for (int c : cut)
          if (i == c || i == (c + 1) % nr || (i + 1) % nr == c) adjacent = true;
        if (adjacent) continue;
        const double d = (vertices_copy[ring[i]] - vertices_copy[split_from]).normalized().dot(ahead);
        if (d > best) {
          best = d;
          iw = i;
        }
      }
      if (iw < 0) return false;
      // v plus at most one more seam vertex (the seam cutting off the tile
      // corner). More means the seam winds around x; a fan right through it
      // would let fillets from different parts of the seam overlap.
      // Seam vertices of another, distant part of the seam (across a gap
      // between strokes) do not count.
      int cut_near = 0;
      for (int c : cut)
        if ((vertices_copy[ring[c]] - vertices_copy[x]).norm() < 3 * std::fabs(r_)) cut_near++;
      if (cut_near > 2) {
        // Still too many: if only two are really close (within 2 r), split
        // just for those. The others (across a narrow gap, e.g. inside an
        // "n") are not cut - a diagonal to them would cross the gap; they
        // stay in two faces, both holding both of their seam edges, and the
        // radius limit across the face keeps the fillets apart.
        std::vector<int> near, far;
        for (int c : cut)
          ((vertices_copy[ring[c]] - vertices_copy[x]).norm() < 2 * std::fabs(r_) ? near : far)
            .push_back(c);
        if (near.size() > 2 || !list_included(near, iv)) return false;
        for (int c : far) cut_far.insert(ring[c]);
        cut = near;
        // w must not sit next to the remaining cuts only
        iw = -1;
        best = -2;
        for (int i = 0; i < nr; i++) {
          if (isSelected(ring[i])) continue;
          bool adjacent = false;
          for (int c : cut)
            if (i == c || i == (c + 1) % nr || (i + 1) % nr == c) adjacent = true;
          if (adjacent) continue;
          const double d = (vertices_copy[ring[i]] - vertices_copy[split_from]).normalized().dot(ahead);
          if (d > best) {
            best = d;
            iw = i;
          }
        }
        if (iw < 0) return false;
      }
      std::vector<int> cuts{iw};  // in ring order starting at w
      for (int k = 1; k < nr; k++)
        if (list_included(cut, (iw + k) % nr)) cuts.push_back((iw + k) % nr);
      for (size_t t = 0; t < cuts.size(); t++) {
        const int from = cuts[t], to = cuts[(t + 1) % cuts.size()];
        IndexedFace piece;
        for (int i = from;; i = (i + 1) % nr) {
          piece.push_back(ring[i]);
          if (i == to) break;
        }
        if (from != iw && to != iw) piece.push_back(ring[iw]);
        pieces.push_back(piece);
      }
    } else {
      pieces = {IndexedFace(ring.begin(), ring.end())};
    }

    // seam vertices keep their number of faces
    for (int u : ring) {
      const int before = facesWith(u);
      int after = 0;
      for (const auto& p : pieces)
        if (std::find(p.begin(), p.end(), u) != p.end()) after++;
      if (!isSelected(u)) continue;
      if (before != after && !(cut_far.count(u) && before == 2 && after == 1 && polinds[u].size() == 3))
        return false;
    }

    // pieces must be simple and keep the orientation (projected on navg);
    // holes of the kept face must not cross the new boundary
    const Vector3d ax =
      (std::fabs(navg[0]) < 0.9 ? Vector3d(1, 0, 0) : Vector3d(0, 1, 0)).cross(navg).normalized();
    const Vector3d ay = navg.cross(ax);
    auto P2 = [&](int vi) { return Vector2d(vertices_copy[vi].dot(ax), vertices_copy[vi].dot(ay)); };
    auto cr = [](const Vector2d& a, const Vector2d& b, const Vector2d& c) {
      return (b - a).x() * (c - a).y() - (b - a).y() * (c - a).x();
    };
    auto crosses = [&](int a, int b, int c, int d) {
      if (a == c || a == d || b == c || b == d) return false;
      const Vector2d A = P2(a), B = P2(b), C = P2(c), D = P2(d);
      return cr(A, B, C) * cr(A, B, D) < 0 && cr(C, D, A) * cr(C, D, B) < 0;
    };
    std::vector<const IndexedFace *> holes;
    if (keep_face >= 0)
      for (size_t h = 0; h < faceParents.size(); h++)
        if (faceParents[h] == keep_face) holes.push_back(&merged[h]);
    for (const auto& p : pieces) {
      const int n = p.size();
      if (n < 3) return false;
      double area = 0;
      for (int i = 0; i < n; i++) area += cr(Vector2d(0, 0), P2(p[i]), P2(p[(i + 1) % n]));
      if (area <= 0) return false;
      for (int i = 0; i < n; i++)
        for (int j = i + 2; j < n; j++) {
          if (i == 0 && j == n - 1) continue;
          if (crosses(p[i], p[(i + 1) % n], p[j], p[(j + 1) % n])) return false;
        }
      for (const auto *h : holes)
        for (size_t i = 0; i < h->size(); i++)
          for (int j = 0; j < n; j++)
            if (crosses((*h)[i], (*h)[(i + 1) % h->size()], p[j], p[(j + 1) % n])) return false;
    }

    // rebuild merged: pieces take the slots of the first faces (the kept
    // face keeps its slot so its holes stay attached), the rest is dropped
    std::vector<int> slots;
    if (keep_face >= 0) slots.push_back(keep_face);
    for (int fi : order)
      if (slots.size() < pieces.size() && fi != keep_face) slots.push_back(fi);
    std::vector<bool> drop(merged.size(), false);
    for (int fi : star) drop[fi] = true;
    std::map<int, int> slot_piece;
    for (size_t i = 0; i < slots.size(); i++) {
      drop[slots[i]] = false;
      slot_piece[slots[i]] = i;
    }
    startDissolving();
    for (int fi : star) {  // the pieces are not planar: keep the tile normals of their edges
      const auto& f = merged[fi];
      for (size_t j = 0; j < f.size(); j++)
        edgeNormal.emplace(std::make_pair(f[j], f[(j + 1) % f.size()]),
                           normalOfEdge(fi, f[j], f[(j + 1) % f.size()]));
    }
    std::vector<IndexedFace> new_merged;
    std::vector<int> new_parents;
    std::vector<std::vector<Fold>> new_folds;
    std::vector<Vector3d> new_base;
    std::vector<int> old_to_new(merged.size(), -1);
    for (size_t i = 0; i < merged.size(); i++) {
      if (drop[i]) continue;
      old_to_new[i] = new_merged.size();
      auto sp = slot_piece.find(i);
      new_merged.push_back(sp != slot_piece.end() ? pieces[sp->second] : merged[i]);
      new_folds.push_back(foldsOf[i]);
      new_base.push_back(baseNormal[i]);
    }
    for (size_t i = 0; i < merged.size(); i++) {
      if (drop[i]) continue;
      new_parents.push_back(faceParents[i] >= 0 ? old_to_new[faceParents[i]] : -1);
    }
    for (size_t k = slots.size(); k < pieces.size(); k++) {  // more pieces than faces
      new_merged.push_back(pieces[k]);
      new_parents.push_back(-1);
      new_folds.push_back({});
      new_base.push_back(polyNormal(pieces[k]));
    }
    EdgeKey failed;
    if (!validateFilletEdgePairs(new_merged, failed)) return false;
    merged = std::move(new_merged);
    faceParents = std::move(new_parents);
    foldsOf = std::move(new_folds);
    baseNormal = std::move(new_base);
    newnormals = calcTriangleNormals(vertices_copy, merged);
    return true;
  };

  // Predicted fillet foot at seam vertex v on the face holding both its
  // seam edges (prev a, next b in that loop); material is on the left with
  // respect to the outer polygon's normal.
  auto predictFoot = [&](int v, int a, int b, const Vector3d& n, double radius) {
    const Vector3d i1 = n.cross(vertices_copy[b] - vertices_copy[v]).normalized();
    const Vector3d i2 = n.cross(vertices_copy[v] - vertices_copy[a]).normalized();
    const double denom = 1 + i1.dot(i2);
    if (denom < 1e-6) return Vector3d(vertices_copy[v]);
    return Vector3d(vertices_copy[v] + radius * (i1 + i2) / denom);
  };

  // Miter foot direction at seam vertex u in face fi, which runs x -> u -> y
  // along the seam, taken in the local tile plane at u: perpendicular to the
  // mean seam direction, scaled so the foot is at distance 1 from both seam
  // edges. In a planar face this is the ordinary miter. It is needed where
  // the two seam edges lie on different tiles of a reshaped (non-planar)
  // face: the bisector of the two seam edges then leaves the surface.
  //  - u left with 2 faces by growAcross: the seam is nearly straight, the
  //    bisector points along its curvature, for both faces the same way;
  //  - u on a piece made by removeVertex: the foot would float above it.
  auto localMiter = [&](int u, int fi, int x, int y) -> Vector3d {
    const Vector3d tx = (vertices_copy[u] - vertices_copy[x]).normalized();
    const Vector3d ty = (vertices_copy[y] - vertices_copy[u]).normalized();
    const Vector3d nF =
      (normalOfEdge(fi, x, u).normalized() + normalOfEdge(fi, u, y).normalized()).normalized();
    const Vector3d d = nF.cross(tx + ty).normalized();  // the face is left of the travel direction
    const double sn = 0.5 * (d.cross(tx).norm() + d.cross(ty).norm());
    return d / std::max(sn, 0.1);
  };
  // The miter of a nearly straight seam corner is ill-conditioned: the
  // bisector of the two seam edges, with its corrections, can leave the
  // face plane (seen: 18 degrees, the foot 0.06 inside the sphere). Where it
  // differs from the miter point in the face plane (the one predicted for
  // the radius checks) by more than 5 degrees, take that one instead.
  auto inPlaneMiter = [&](int u, int fi, int x, int y, const Vector3d& e) -> Vector3d {
    const int o = outerOf(fi);
    const Vector3d nb = (dissolving ? baseNormalOf(o) : polyNormal(merged[fi])).normalized();
    const Vector3d pf = predictFoot(u, x, y, nb, 1.0) - vertices_copy[u];
    if (pf.norm() < 1e-9) return e;
    if (pf.normalized().dot(e.normalized()) > cos(5.0 * M_PI / 180.0)) return e;
    return pf;
  };
  auto useLocalMiter = [&](int u, int fi, int x, int y) {
    if (faceParents[fi] != -1) return false;
    if (seam_two_faces.count(u)) return true;
    if (!dissolving) return false;
    auto ix = edgeNormal.find({x, u}), iy = edgeNormal.find({u, y});
    if (ix == edgeNormal.end() || iy == edgeNormal.end()) return false;
    return ix->second.normalized().dot(iy->second.normalized()) < cos(0.5 * M_PI / 180.0);
  };

  do {
    improved = false;  // fix short edges until happy
    std::vector<int> lockouts;

    polinds.clear();
    polposs.clear();
    intList empty;
    for (size_t i = 0; i < vertices_copy.size(); i++) {
      polinds.push_back(empty);
      polposs.push_back(empty);
    }
    for (size_t i = 0; i < merged.size(); i++) {
      for (size_t j = 0; j < merged[i].size(); j++) {
        int ind = merged[i][j];
        polinds[ind].push_back(i);
        polposs[ind].push_back(j);
      }
    }

    // create Edge DB
    int error;
    edge_db = createEdgeDb(merged, error);
    if (error)
      LOG(message_group::Warning,
          "Resulting fillet is not manifold anymore, further processing might be inaccurate");

    // A plain vertex practically on the seam (a sphere vertex a hair's
    // breadth off the letter wall, closer than r/20 to a seam vertex)
    // squeezes the fillet there to nothing and cannot be removed without
    // cutting the seam in several places. Weld it onto that seam vertex.
    if (!dissolving) {
      bool welded = false;
      for (size_t fi = 0; fi < merged.size() && !welded; fi++) {
        const auto& f = merged[fi];
        for (size_t j = 0; j < f.size() && !welded; j++) {
          const int a = f[j], b = f[(j + 1) % f.size()];
          if (corner_selected[a] == corner_selected[b]) continue;
          const int s = corner_selected[a] ? a : b, x = corner_selected[a] ? b : a;
          if ((vertices_copy[x] - vertices_copy[s]).norm() >= 0.05 * std::fabs(r_)) continue;
          if (faceParents[fi] >= 0) continue;
          std::vector<IndexedFace> new_merged;
          std::vector<int> new_parents, old_to_new(merged.size(), -1);
          for (size_t i = 0; i < merged.size(); i++) {
            IndexedFace g;
            for (int w : merged[i]) {
              const int ww = (w == x) ? s : w;
              if (g.empty() || g.back() != ww) g.push_back(ww);
            }
            while (g.size() > 1 && g.front() == g.back()) g.pop_back();
            if (g.size() < 3) continue;
            old_to_new[i] = new_merged.size();
            new_merged.push_back(g);
          }
          for (size_t i = 0; i < merged.size(); i++)
            if (old_to_new[i] >= 0)
              new_parents.push_back(faceParents[i] >= 0 ? old_to_new[faceParents[i]] : -1);
          bool bad_parent = false;  // a face with holes must not vanish
          for (size_t i = 0; i < merged.size(); i++)
            if (old_to_new[i] < 0 &&
                std::find(faceParents.begin(), faceParents.end(), (int)i) != faceParents.end())
              bad_parent = true;
          EdgeKey failed;
          if (bad_parent || !validateFilletEdgePairs(new_merged, failed)) continue;
          merged = std::move(new_merged);
          faceParents = std::move(new_parents);
          newnormals = calcTriangleNormals(vertices_copy, merged);
          welded = true;
        }
      }
      if (welded) {
        improved = true;
        continue;
      }
    }

    // A seam vertex already in only 2 faces in the input (a pass-through
    // vertex of the letter outline: both faces hold both of its edges) is
    // a 2-face seam vertex like those growAcross makes.
    for (size_t u = 0; u < vertices_copy.size(); u++) {
      if (!corner_selected[u] || polinds[u].size() != 2 || seam_two_faces.count(u)) continue;
      const auto& f0 = merged[polinds[u][0]];
      const auto& f1 = merged[polinds[u][1]];
      const int n0 = f0.size(), j0 = polposs[u][0], n1 = f1.size(), j1 = polposs[u][1];
      if (f0[(j0 + 1) % n0] == f1[(j1 + n1 - 1) % n1] && f0[(j0 + n0 - 1) % n0] == f1[(j1 + 1) % n1])
        seam_two_faces.insert(u);
    }

    // A seam vertex in 4 faces: the seam passes exactly through the end of a
    // facet edge on both of its sides (e.g. where a vertical facet edge of a
    // curved letter wall meets the sphere exactly at a tile edge). No face
    // holds both seam edges, so the vertex would drop out of the seam and
    // the fillet would end on both sides of it, leaving a notch. Merge the
    // two faces across the flatter of its two plain edges; then it is an
    // ordinary seam vertex in 3 faces. With more faces (a sphere vertex
    // lying right on the letter wall) this repeats until 3 are left.
    if (!dissolving) {
      bool merged4 = false;
      std::vector<bool> has_child(merged.size(), false);
      for (int p : faceParents)
        if (p >= 0) has_child[p] = true;
      for (size_t u = 0; u < vertices_copy.size() && !merged4; u++) {
        if (!corner_selected[u] || polinds[u].size() < 4) continue;
        int nsharp = 0, best_f = -1, best_g = -1, best_w = -1;
        double best_d = -2;
        for (size_t k = 0; k < polinds[u].size(); k++) {
          const auto& f = merged[polinds[u][k]];
          const int w = f[(polposs[u][k] + 1) % f.size()];
          auto it = edge_db.find(EdgeKey(u, w));
          if (it == edge_db.end() || it->second.facea < 0 || it->second.faceb < 0) {
            nsharp = -100;
            break;
          }
          const Vector3d na = calcTriangleNormal(vertices_copy, merged[it->second.facea]).head<3>();
          const Vector3d nb = calcTriangleNormal(vertices_copy, merged[it->second.faceb]).head<3>();
          const double d = na.dot(nb);
          if (d < cos_minang) {
            if (corner_selected[w]) nsharp++;
            else nsharp = -100;  // a feature edge leaving the seam
            continue;
          }
          // rather not towards another seam vertex: it would lose a face
          const double score = d - (corner_selected[w] ? 1.0 : 0.0);
          if (score > best_d) {
            best_d = score;
            best_f = polinds[u][k];
            best_w = w;
            best_g = it->second.facea == best_f ? it->second.faceb : it->second.facea;
          }
        }
        if (nsharp != 2 || best_f < 0 || best_g == best_f) continue;
        if (faceParents[best_f] >= 0 || faceParents[best_g] >= 0 || has_child[best_f] ||
            has_child[best_g])
          continue;
        IndexedFace grown;
        if (!mergeAcross(merged[best_f], merged[best_g], (int)u, grown)) continue;
        for (int k : {best_f, best_g})
          for (size_t j = 0; j < merged[k].size(); j++)
            edgeNormal.emplace(std::make_pair(merged[k][j], merged[k][(j + 1) % merged[k].size()]),
                               polyNormal(merged[k]));
        (void)best_w;
        std::vector<IndexedFace> new_merged;
        std::vector<int> new_parents, old_to_new(merged.size(), -1);
        for (size_t i = 0; i < merged.size(); i++) {
          if ((int)i == best_g) continue;
          old_to_new[i] = new_merged.size();
          new_merged.push_back((int)i == best_f ? grown : merged[i]);
        }
        for (size_t i = 0; i < merged.size(); i++)
          if ((int)i != best_g)
            new_parents.push_back(faceParents[i] >= 0 ? old_to_new[faceParents[i]] : -1);
        EdgeKey failed;
        if (!validateFilletEdgePairs(new_merged, failed)) continue;
        merged = std::move(new_merged);
        faceParents = std::move(new_parents);
        newnormals = calcTriangleNormals(vertices_copy, merged);
        merged4 = true;
      }
      if (merged4) {
        improved = true;
        continue;
      }
    }

    // which rounded edges in a corner coner_rounds[vert]=[other_verts]
    corner_rounds.clear();
    for (size_t i = 0; i < vertices_copy.size(); i++) corner_rounds.push_back(empty);

    for (auto& e : edge_db) {
      if (edgeSelected(e.first.ind1, e.first.ind2)) {
        assert(e.second.facea >= 0);
        assert(e.second.faceb >= 0);
        auto& facea = merged[e.second.facea];
        auto& faceb = merged[e.second.faceb];
        Vector3d fan = calcTriangleNormal(vertices_copy, facea).head<3>();
        Vector3d fbn = calcTriangleNormal(vertices_copy, faceb).head<3>();
        double d = fan.dot(fbn);
        e.second.sel = 0;
        if (dissolving) {
          // Once tiles are merged or removed, polygons are larger and not
          // planar; their averaged normals could make a plain tile edge look
          // like a feature edge. Keep the selection made before reshaping.
          if (!frozen_sel.count(
                {std::min(e.first.ind1, e.first.ind2), std::max(e.first.ind1, e.first.ind2)}))
            continue;
        } else if (d >= cos_minang) {
          continue;  // dont create facets when the angle conner is too small
        }
        // A seam vertex sits in 3 faces (two on one side of the seam), or in
        // 2 if growAcross merged the faces on one side of it; then both
        // faces hold both of its seam edges and get a miter.
        auto okCorner = [&](int u) {
          return polinds[u].size() == 3 || (polinds[u].size() == 2 && seam_two_faces.count(u));
        };
        if (!okCorner(e.first.ind1)) continue;  // start must be 3edge corner
        if (!okCorner(e.first.ind2)) continue;  // start must be 3edge corner

        e.second.sel = 1;
        corner_rounds[e.first.ind1].push_back(e.first.ind2);
        corner_rounds[e.first.ind2].push_back(e.first.ind1);
      }
    }

    if (!corner_rounds_frozen_set) {
      corner_rounds_frozen = corner_rounds;
      corner_rounds_frozen_set = true;
    }

    // Weld too-short selected fillet edges. A selected edge shorter than
    // 2*r_ leaves no room for an unmodified fillet to fit -- that's what
    // produced the self-intersecting spikes at 3-way corners. Collapse
    // such edges directly on `merged`: wherever ind2 stood, use ind1
    // instead, and drop the now-degenerate ind1-ind1 entries this
    // creates. This works purely on `merged`/`vertices_copy`, never on
    // edge_db (whose indices we're about to invalidate), and only looks
    // at edges edge_db has already confirmed are sel==1 -- the same
    // narrow scope the old, crashing plane-intersection code used.
    if (!dissolving) {
      std::vector<int> remap(vertices_copy.size());
      for (size_t i = 0; i < remap.size(); i++) remap[i] = (int)i;
      auto find_root = [&](int x) {
        while (remap[x] != x) {
          remap[x] = remap[remap[x]];
          x = remap[x];
        }
        return x;
      };

      bool any_weld = false;
      for (auto& e : edge_db) {
        if (!e.second.sel) continue;
        // Only handle the exact transition case: one end of the short
        // edge is a normal, fully-selected 2-edge corner (legitimately
        // short by design -- fine curve tessellation, must NOT be
        // touched), the other end is a genuine 3-way junction. Drop the
        // 2-rounding vertex into the 3-rounding one. Edges where both
        // ends are already 3-way (like the crossbar's own long edges) or
        // both are normal 2-way corners are left alone entirely.
        int s1 = (int)corner_rounds_frozen[e.first.ind1].size();
        int s2 = (int)corner_rounds_frozen[e.first.ind2].size();
        int keep, drop;
        if (s1 == 3 && s2 == 2) {
          keep = e.first.ind1;
          drop = e.first.ind2;
        } else if (s1 == 2 && s2 == 3) {
          keep = e.first.ind2;
          drop = e.first.ind1;
        } else {
          continue;
        }
        int rkeep = find_root(keep), rdrop = find_root(drop);
        if (rkeep == rdrop) continue;
        double len = (vertices_copy[rkeep] - vertices_copy[rdrop]).norm();
        if (len > 2 * r_) continue;
        remap[rdrop] = rkeep;  // delete the 2-rounding vertex into the 3-rounding one
        any_weld = true;
      }
      if (any_weld) {
        // Each face maps to at most one output face now (dropped
        // entirely if welding collapsed it below 3 points, otherwise
        // kept as-is) -- no more splitting, so a single old-index ->
        // new-index map is enough to keep faceParents in lockstep.
        std::vector<IndexedFace> cleaned_faces;
        std::unordered_map<int, int> old_to_new;
        cleaned_faces.reserve(merged.size());
        for (size_t old_i = 0; old_i < merged.size(); old_i++) {
          IndexedFace remapped = merged[old_i];
          for (auto& v : remapped) v = find_root(v);
          IndexedFace cleaned;
          for (int v : remapped) {
            if (cleaned.empty() || cleaned.back() != v) cleaned.push_back(v);
          }
          while (cleaned.size() > 1 && cleaned.front() == cleaned.back()) cleaned.pop_back();
          if (cleaned.size() < 3) continue;  // welded away entirely
          old_to_new[(int)old_i] = (int)cleaned_faces.size();
          cleaned_faces.push_back(std::move(cleaned));
        }
        // faceParents is index-parallel to merged and marks hole faces
        // (faceParents[i] != -1 -> face i is a hole, value = its parent's
        // index). merged just got rebuilt/reordered, so this has to be
        // rebuilt in lockstep or every hole/parent lookup downstream
        // (including the fanf/fbnf "is this edge part of a hole" checks)
        // silently points at the wrong face.
        std::vector<int> new_faceParents(cleaned_faces.size(), -1);
        for (auto& [old_i, new_i] : old_to_new) {
          int old_parent = faceParents[old_i];
          if (old_parent < 0) continue;
          auto it = old_to_new.find(old_parent);
          new_faceParents[new_i] = (it != old_to_new.end()) ? it->second : -1;
        }
        merged = std::move(cleaned_faces);
        faceParents = std::move(new_faceParents);
        // newnormals is likewise index-parallel to merged (used later as
        // the exact normal tessellatePolygonWithHoles projects into) and
        // has exactly the same "goes stale the moment merged is rebuilt"
        // problem faceParents had. Recompute it fresh from the new
        // merged/vertices_copy rather than trying to carry old entries
        // forward -- same approach the pre-existing sliver-collapse code
        // below already uses after its own merged-editing.
        newnormals = calcTriangleNormals(vertices_copy, merged);
        improved = true;
        continue;  // re-derive polinds/edge_db/corner_rounds from scratch
      }
    }
    // Boolean operations with a tiny overlap can leave sliver edges around the
    // seam. Collapse those before constructing fillet patches.
    if (min_edge_len > 0 && !dissolving) {
      auto candidate = edge_db.end();
      for (auto edge = edge_db.begin(); edge != edge_db.end(); ++edge) {
        const int ind1 = edge->first.ind1;
        const int ind2 = edge->first.ind2;
        const double edge_len = (vertices_copy[ind1] - vertices_copy[ind2]).norm();
        if (edge_len >= min_edge_len) continue;
        if (candidate == edge_db.end() || ind1 < candidate->first.ind1 ||
            (ind1 == candidate->first.ind1 && ind2 < candidate->first.ind2)) {
          candidate = edge;
        }
      }

      if (candidate != edge_db.end()) {
        const auto vertices_before_collapse = vertices_copy;
        const auto merged_before_collapse = merged;
        const auto face_parents_before_collapse = faceParents;
        const auto normals_before_collapse = newnormals;
        const auto selected_before_collapse = corner_selected;
        auto& e = *candidate;
        int keep = e.first.ind1;
        int drop = e.first.ind2;

        const bool keep_selected =
          keep < static_cast<int>(corner_selected.size()) && corner_selected[keep];
        const bool drop_selected =
          drop < static_cast<int>(corner_selected.size()) && corner_selected[drop];
        if (!keep_selected && drop_selected) std::swap(keep, drop);
        if (keep_selected && drop_selected) {
          vertices_copy[keep] = 0.5 * (vertices_copy[keep] + vertices_copy[drop]);
        }
        if (drop < static_cast<int>(corner_selected.size())) corner_selected[drop] = false;

        for (size_t face_index = 0; face_index < merged.size(); face_index++) {
          auto& face = merged[face_index];
          const int size = static_cast<int>(face.size());
          int duplicate = -1;
          for (int i = 0; i < size; i++) {
            if (face[i] != drop) continue;
            face[i] = keep;
            if (face[(i + 1) % size] == keep || face[(i + size - 1) % size] == keep) duplicate = i;
          }
          if (duplicate != -1) face.erase(face.begin() + duplicate);
          if (face.size() >= 3) continue;

          merged.erase(merged.begin() + static_cast<long>(face_index));
          faceParents.erase(faceParents.begin() + static_cast<long>(face_index));
          newnormals.erase(newnormals.begin() + static_cast<long>(face_index));
          for (int& parent : faceParents) {
            if (parent == static_cast<int>(face_index)) parent = -1;
            else if (parent > static_cast<int>(face_index)) parent--;
          }
          face_index--;
        }
        if (validateCollapsedMesh(merged, vertices_copy, newnormals)) {
          newnormals = calcTriangleNormals(vertices_copy, merged);
          improved = true;
        } else {
          vertices_copy = vertices_before_collapse;
          merged = merged_before_collapse;
          faceParents = face_parents_before_collapse;
          newnormals = normals_before_collapse;
          corner_selected = selected_before_collapse;
        }
      }
    }

    // Grow tiles whose fillet foot would not fit (see growAcross). Weld and
    // sliver passes above are skipped once this started: they had
    // converged, merging moves no vertex, and re-running them would pick up
    // candidates they had given up on.
    if (!improved && r_ > 0) {
      std::vector<bool> has_hole(merged.size(), false);
      for (size_t j = 0; j < faceParents.size(); j++)
        if (faceParents[j] >= 0) has_hole[faceParents[j]] = true;
      for (size_t v = 0; v < corner_rounds.size() && !improved; v++) {
        if (corner_rounds[v].size() != 2) continue;
        for (size_t k = 0; k < polinds[v].size(); k++) {
          const int fi = polinds[v][k];
          const auto& f = merged[fi];
          const int n = f.size(), j = polposs[v][k];
          const int a = f[(j + n - 1) % n], b = f[(j + 1) % n];
          if (!list_included(corner_rounds[v], a) || !list_included(corner_rounds[v], b)) continue;
          const int outer = outerOf(fi);
          const Vector3d nb = baseNormalOf(outer).normalized();
          Vector3d m;
          if (outer == fi && useLocalMiter(v, fi, a, b))
            m = vertices_copy[v] + std::fabs(r_) * localMiter(v, fi, a, b);
          else m = applyFolds(outer, vertices_copy[v], predictFoot(v, a, b, nb, std::fabs(r_)), nb);
          int ep, eq;
          if (!footOutside(outer, vertices_copy[v], m, ep, eq)) continue;
          if (growAcross(outer, ep, eq, has_hole)) {
            improved = true;
            break;
          }
          // The foot leaves through a tile edge that starts at a seam vertex
          // s and cannot be dissolved (its plain end would be left between
          // two polygons only): remove the plain end instead, splitting its
          // tiles by a diagonal from s.
          if (isSelected(ep) != isSelected(eq)) {
            const int sv = isSelected(ep) ? ep : eq, x = isSelected(ep) ? eq : ep;
            if (removeVertex(x, sv, -1, has_hole)) {
              improved = true;
              break;
            }
          }
        }
      }
      // On the non-mitered faces the fillet boundary runs along the
      // ordinary edge v->o. If that edge runs almost along the seam, the
      // foot lands far away along it (r / sin) and the bevel is skewed:
      // dissolve the edge, then v holds both seam edges in one face and gets
      // a proper miter (see growAcross).
      for (size_t v = 0; v < corner_rounds.size() && !improved; v++) {
        if (corner_rounds[v].size() != 2) continue;
        for (size_t k = 0; k < polinds[v].size() && !improved; k++) {
          const int fi = polinds[v][k];
          const auto& f = merged[fi];
          const int n = f.size(), j = polposs[v][k];
          const int a = f[(j + n - 1) % n], o = f[(j + 1) % n];
          if (!list_included(corner_rounds[v], a) || list_included(corner_rounds[v], o)) continue;
          const Vector3d u = (vertices_copy[o] - vertices_copy[v]).normalized();
          const double sn = u.cross((vertices_copy[a] - vertices_copy[v]).normalized()).norm();
          if (sn >= 0.5) continue;
          // A chord to another seam vertex (the seam doubling back past a
          // sliver tile): the setback along it collapses the radius, so it
          // is dissolved whatever its length.
          if (!isSelected(o)) {
            if (sn < 0.05) continue;
            // only if the skewed foot would really land on that edge; if the
            // edge is too short, the radius limit / removeVertex deal with it
            // (or nearly: up to twice its length; the radius limit would
            // otherwise cut the radius a lot over a long stretch)
            if (std::fabs(r_) / sn > 2 * (vertices_copy[o] - vertices_copy[v]).norm()) continue;
          }
          if (growAcross(fi, (int)v, o, has_hole)) improved = true;
        }
      }
      // On a non-mitered face the boundary runs along the ordinary edge
      // v->o. If that edge is too short, remove o (see removeVertex): the
      // edge is replaced by a longer diagonal from v.
      for (size_t v = 0; v < corner_rounds.size() && !improved; v++) {
        if (corner_rounds[v].size() != 2) continue;
        std::map<int, double> need;  // ordinary neighbour -> required length
        for (size_t k = 0; k < polinds[v].size(); k++) {
          const auto& f = merged[polinds[v][k]];
          const int n = f.size(), j = polposs[v][k];
          const int a = f[(j + n - 1) % n], b = f[(j + 1) % n];
          const bool ina = list_included(corner_rounds[v], a), inb = list_included(corner_rounds[v], b);
          if (ina == inb) continue;  // mitered face, or no seam edge here
          const int o = ina ? b : a, seamnb = ina ? a : b;
          const Vector3d u = (vertices_copy[o] - vertices_copy[v]).normalized();
          const double sn = u.cross((vertices_copy[seamnb] - vertices_copy[v]).normalized()).norm();
          if (sn < 1e-3) continue;
          need[o] = std::max(need[o], std::fabs(r_) / sn);
        }
        for (const auto& [o, l] : need) {
          if ((vertices_copy[o] - vertices_copy[v]).norm() >= l || isSelected(o)) continue;
          if (removeVertex(o, v, -1, has_hole)) {
            improved = true;
            break;
          }
        }
      }
    }
  } while (improved == true);

  // start builder with existing vertices to have VertexIndex available
  //
  PolySetBuilder builder;
  for (size_t i = 0; i < vertices_copy.size(); i++) {
    builder.vertexIndex(vertices_copy[i]);  // allocate all vertices in the right order
  }

  SearchReplace s;
  std::vector<SearchReplace> sp;

  // Two fillet strips meeting at the same 2-rounding corner evaluate the same
  // boundary curve from opposite sides (once at f=0, once at f=1, with the
  // vectors in swapped order). The results agree only up to rounding, and
  // PolySetBuilder::vertexIndex() deduplicates by exact value, so the strips
  // ended up with distinct, ~1e-15 apart vertices and the output was not
  // watertight. Pool the curve points per corner vertex and reuse any point
  // within a small tolerance.
  const double weld_eps = 1e-9 * std::max(1.0, std::fabs(r_));
  std::unordered_map<int, std::vector<std::pair<Vector3d, int>>> corner_points;
  auto cornerVertex = [&](int corner, const Vector3d& pt) -> int {
    auto& pool = corner_points[corner];
    for (const auto& [pos, ind] : pool) {
      if ((pos - pt).norm() <= weld_eps) return ind;
    }
    int ind = builder.vertexIndex(pt);
    pool.emplace_back(pt, ind);
    return ind;
  };

  // At a 2-rounding corner (the seam bends around a convex edge of one of
  // the solids) exactly one face carries both seam edges and gets a mitered
  // offset at perpendicular distance r. Each of the two other faces has one
  // seam edge and one ordinary edge; there the fillet boundary is placed on
  // that ordinary edge. Moving it by r *along* that edge only gives a
  // perpendicular distance of r*sin(alpha), so for steep edges the strip got
  // twisted (e.g. 0.09 on one side vs. 0.3 on the other). Place it at
  // r/sin(alpha) instead, and if the ordinary edge is too short for that,
  // shrink the radius for this corner. The radius is per corner vertex so
  // both strips meeting there share the same mitered point.
  //
  // Both strips meeting at the corner end on the SAME ordinary edge (the
  // convex edge the seam bends around), so they must also agree on where
  // that end point sits. Each strip sees the edge under its own angle, so
  // use the smallest sine of all strips for that (corner, edge) pair: every
  // strip then gets at least r of perpendicular clearance and the point is
  // shared, keeping the mesh closed.
  auto sinToEdge = [&](int corner, int other, const Vector3d& seamdir) {
    Vector3d u = vertices_copy[other] - vertices_copy[corner];
    double len = u.norm();
    if (len < 1e-12) return 0.0;
    return (u / len).cross(seamdir).norm();
  };
  constexpr double MIN_SIN_SETBACK = 1e-3;  // nearly collinear: keep old behaviour
  // How much of the ordinary edge one setback may use: just under half of it
  // if the far end is a fillet vertex too (it may set back from the other
  // side), the whole edge otherwise -- never beyond its far end. A setback
  // that exactly consumes the edge is intended (e.g. r equal to the plate
  // thickness turns a box into a frustum, see issue-511).
  constexpr double MAX_SETBACK_FRACTION_SHARED = 0.49;  // same limit as the 2D fillet
  constexpr double MAX_SETBACK_FRACTION_FREE = 1.0;
  constexpr double MAX_SETBACK_FRACTION_RESHAPED = 0.9;
  std::vector<double> r_corner(vertices_copy.size(), r_);
  std::map<std::pair<int, int>, double> setback_sin;  // (corner, other) -> smallest sine
  auto sharedSin = [&](int corner, int other) {
    auto it = setback_sin.find({corner, other});
    return it == setback_sin.end() ? 1.0 : it->second;
  };
  for (auto& e : edge_db) {
    if (e.second.sel != 1) continue;
    const auto& facea = merged[e.second.facea];
    const auto& faceb = merged[e.second.faceb];
    const int na = facea.size(), nb = faceb.size();
    const Vector3d seamdir = (vertices_copy[e.first.ind2] - vertices_copy[e.first.ind1]).normalized();
    const int ends[2] = {e.first.ind1, e.first.ind2};
    const int others[2][2] = {{facea[(e.second.posa + na - 1) % na], faceb[(e.second.posb + 2) % nb]},
                              {facea[(e.second.posa + 2) % na], faceb[(e.second.posb + nb - 1) % nb]}};
    for (int k = 0; k < 2; k++) {
      const int v = ends[k];
      if (corner_rounds[v].size() != 2) continue;
      for (int o : others[k]) {
        if (list_included(corner_rounds[v], o)) continue;  // mitered side
        double sn = sinToEdge(v, o, seamdir);
        if (sn < MIN_SIN_SETBACK) continue;
        auto [it, inserted] = setback_sin.emplace(std::make_pair(v, o), sn);
        if (!inserted) it->second = std::min(it->second, sn);
        double len = (vertices_copy[o] - vertices_copy[v]).norm();
        const bool far_is_fillet = o < static_cast<int>(corner_selected.size()) && corner_selected[o];
        // Once the surface has been reshaped, a foot must not land exactly on
        // the far vertex: the face would collapse and a merged, non-planar
        // neighbour could be tessellated across the collapsed corner.
        const double frac = far_is_fillet
                              ? MAX_SETBACK_FRACTION_SHARED
                              : (dissolving ? MAX_SETBACK_FRACTION_RESHAPED : MAX_SETBACK_FRACTION_FREE);
        const double allowed = frac * len * sn;
        if (allowed < std::fabs(r_corner[v])) r_corner[v] = std::copysign(allowed, r_);
      }
    }
  }

  // Seam across the face: where the face between two parts of the seam (e.g.
  // the narrow sphere wedge between the strokes of a "y") is narrower than
  // two fillets, the feet from both sides would cross. Limit the radius so
  // the foot stays within half the distance to the seam straight ahead, on
  // the mitered face (miter direction) as well as on the others (along the
  // ordinary edge).
  for (size_t v = 0; v < corner_rounds.size(); v++) {
    if (corner_rounds[v].size() != 2) continue;
    for (size_t k = 0; k < polinds[v].size(); k++) {
      const int fi = polinds[v][k];
      const auto& f = merged[fi];
      const int n = f.size(), j = polposs[v][k];
      const int a = f[(j + n - 1) % n], b = f[(j + 1) % n];
      const bool ina = list_included(corner_rounds[v], a), inb = list_included(corner_rounds[v], b);
      Vector3d d;  // foot of radius 1
      if (ina && inb) {
        const int outer = outerOf(fi);
        const Vector3d nb = (dissolving ? baseNormalOf(outer) : polyNormal(merged[outer])).normalized();
        d = predictFoot((int)v, a, b, nb, 1.0) - vertices_copy[v];
      } else if (ina != inb) {
        const int o = ina ? b : a, sv = ina ? a : b;
        if (isSelected(o)) continue;
        const Vector3d u = (vertices_copy[o] - vertices_copy[v]).normalized();
        const double sn = u.cross((vertices_copy[sv] - vertices_copy[v]).normalized()).norm();
        if (sn < MIN_SIN_SETBACK) continue;
        d = u / sn;
      } else {
        continue;
      }
      const double dl = d.norm();
      if (dl < 1e-9) continue;
      const Vector3d dn = d / dl;
      // v's seam direction in face order (a -> v -> b; on a non-mitered face
      // only one of the two edges is a seam edge)
      const Vector3d tv = (ina && inb ? Vector3d(vertices_copy[b] - vertices_copy[a])
                           : ina      ? Vector3d(vertices_copy[v] - vertices_copy[a])
                                      : Vector3d(vertices_copy[b] - vertices_copy[v]))
                            .normalized();
      for (int i = 0; i < n; i++) {
        const int w1 = f[i], w2 = f[(i + 1) % n];
        if (!edgeSelected(w1, w2)) continue;
        if (w1 == (int)v || w2 == (int)v || list_included(corner_rounds[v], w1) ||
            list_included(corner_rounds[v], w2))
          continue;
        // closest point of that seam edge
        const Vector3d p0 = vertices_copy[w1], e = vertices_copy[w2] - p0;
        // only the opposite side of a channel: that part of the face boundary
        // runs against v's (a zigzagging seam runs along)
        if (e.normalized().dot(tv) > -0.5) continue;
        const double t =
          std::clamp((vertices_copy[v] - p0).dot(e) / std::max(e.squaredNorm(), 1e-18), 0.0, 1.0);
        const Vector3d vec = p0 + t * e - vertices_copy[v];
        const double L = vec.norm();
        if (L < 1e-9 || vec.dot(dn) < 0.7 * L) continue;
        const double allowed = 0.49 * L / dl;
        if (allowed < std::fabs(r_corner[v])) r_corner[v] = std::copysign(allowed, r_);
      }
    }
  }

  // Fallback for feet that still do not fit after growing (e.g. a foot that
  // would have to pass a vertex where several tiles meet): shrink the radius
  // at that corner until the foot is inside, rather than emit a hole that
  // crosses its outer loop.
  if (r_ > 0) {
    for (size_t v = 0; v < corner_rounds.size(); v++) {
      if (corner_rounds[v].size() != 2) continue;
      for (size_t k = 0; k < polinds[v].size(); k++) {
        const int fi = polinds[v][k];
        const auto& f = merged[fi];
        const int n = f.size(), j = polposs[v][k];
        const int a = f[(j + n - 1) % n], b = f[(j + 1) % n];
        if (!list_included(corner_rounds[v], a) || !list_included(corner_rounds[v], b)) continue;
        const int outer = outerOf(fi);
        const Vector3d nb = baseNormalOf(outer).normalized();
        int ep, eq;
        auto fits = [&](double radius) {
          const Vector3d m =
            outer == fi && useLocalMiter(v, fi, a, b)
              ? Vector3d(vertices_copy[v] + radius * localMiter(v, fi, a, b))
              : applyFolds(outer, vertices_copy[v], predictFoot(v, a, b, nb, radius), nb);
          return !footOutside(outer, vertices_copy[v], m, ep, eq);
        };
        const double rc = std::fabs(r_corner[v]);
        if (fits(rc)) continue;
        double lo = 0, hi = rc;
        for (int it = 0; it < 30; it++) {
          const double mid = 0.5 * (lo + hi);
          (fits(mid) ? lo : hi) = mid;
        }
        r_corner[v] = std::copysign(lo, r_);
      }
    }
  }

  // plan fillets of all edges now
  for (auto& e : edge_db) {
    if (e.second.sel == 1) {
      Vector3d p1 = vertices_copy[e.first.ind1];  // both ends of the selected edge
      Vector3d p2 = vertices_copy[e.first.ind2];
      Vector3d p1org = p1, p2org = p2;
      Vector3d dir = p2 - p1;
      if (corner_rounds[e.first.ind1].size() >= 3) p1 += dir.normalized() * r_;
      if (corner_rounds[e.first.ind2].size() >= 3) p2 -= dir.normalized() * r_;
      dir = dir.normalized();  // TODO
      auto& facea = merged[e.second.facea];
      auto& faceb = merged[e.second.faceb];
      //

      int facean = facea.size();
      int facebn = faceb.size();
      double fanf = (faceParents[e.second.facea] != -1) ? -1 : 1;  // is the edge part of a hole
      double fbnf = (faceParents[e.second.faceb] != -1) ? -1 : 1;
      Vector3d fan = calcTriangleNormal(vertices_copy, facea).head<3>();
      Vector3d fbn = calcTriangleNormal(vertices_copy, faceb).head<3>();

      // A 1st side of the edge
      // B 2nd face of the edge
      int indposao, indposbo, indposai, indposbi;
      Vector3d unit;

      indposao = facea[(e.second.posa + facean - 1) % facean];  // o away from edge
      indposai = facea[(e.second.posa + 1) % facean];           // i on edge

      indposbo = faceb[(e.second.posb + 2) % facebn];
      indposbi = faceb[e.second.posb];

      Vector3d e_fa1 = (vertices_copy[indposao] - vertices_copy[facea[e.second.posa]]).normalized() *
                       fanf;  // Facea neben ind1
      Vector3d e_fa1p =
        (vertices_copy[indposai] - vertices_copy[facea[e.second.posa]]) * fanf;  // Face1 nahe  richtung
                                                                                 //
      Vector3d e_fb1 =
        (vertices_copy[indposbo] - vertices_copy[faceb[(e.second.posb + 1) % facebn]]).normalized() *
        fbnf;  // Faceb neben ind1
      Vector3d e_fb1p =
        (vertices_copy[indposbi] - vertices_copy[faceb[(e.second.posb + 1) % facebn]]) * fbnf;

      // mitered sides (face holds both seam edges): their foot may have to
      // be folded over dissolved tile edges, see growAcross
      const bool miterA1 =
        corner_rounds[e.first.ind1].size() == 2 && list_included(corner_rounds[e.first.ind1], indposao);
      const bool miterB1 =
        corner_rounds[e.first.ind1].size() == 2 && list_included(corner_rounds[e.first.ind1], indposbo);
      if (corner_rounds[e.first.ind1].size() == 2) {
        double a = (e_fb1.cross(e_fa1)).dot(dir);
        double b = (fan.cross(fbn)).dot(e_fa1p) * fanf * fbnf;
        if (list_included(corner_rounds[e.first.ind1], indposao)) {
          double ang = (dir).dot(e_fa1.normalized());
          e_fa1 += dir * fanf;
          if (a * b < 0) e_fa1 = -e_fa1 * fanf;
          e_fa1 /= sqrt(1 - ang * ang);
        } else {
          double sn = sharedSin(e.first.ind1, indposao);
          if (sn >= MIN_SIN_SETBACK) e_fa1 /= sn;  // perpendicular distance r
        }

        if (list_included(corner_rounds[e.first.ind1], indposbo)) {
          double ang = (dir).dot(e_fb1.normalized());
          e_fb1 += dir * fbnf;
          if (a * b < 0) e_fb1 = -e_fb1 * fbnf;
          e_fb1 /= sqrt(1 - ang * ang);
        } else {
          double sn = sharedSin(e.first.ind1, indposbo);
          if (sn >= MIN_SIN_SETBACK) e_fb1 /= sn;
        }
      }

      if (corner_rounds[e.first.ind1].size() == 3) {
        if ((fbn.cross(fan)).dot(e_fa1p) < 0 || (fbn.cross(fan)).dot(e_fb1p) < 0) {
          if ((e_fa1p.cross(e_fa1)).dot(fan) * fanf < 0) {
            e_fa1 = -e_fa1 * fanf - 2 * (p2org - p1org).normalized();
          }
          if ((e_fb1p.cross(e_fb1)).dot(fbn) * fbnf > 0) {
            e_fb1 = -e_fb1 * fbnf - 2 * (p2org - p1org).normalized();
          }
        }
        if ((fbn.cross(fan)).dot(e_fb1p) > 0) {
          if ((e_fa1p.cross(e_fa1)).dot(fan) * fanf > 0 && (e_fa1p.cross(e_fb1)).dot(fbn) * fbnf > 0) {
            e_fb1 = -e_fb1 * fbnf - 2 * dir;
          }
          if ((e_fb1p.cross(e_fb1)).dot(fbn) * fbnf < 0 && (e_fb1p.cross(e_fa1)).dot(fan) * fanf < 0) {
            e_fa1 = -e_fa1 * fanf - 2 * dir;
          }
        }
      }
      const bool twoA1 = miterA1 && useLocalMiter(e.first.ind1, e.second.facea, indposao, e.first.ind2);
      const bool twoB1 = miterB1 && useLocalMiter(e.first.ind1, e.second.faceb, e.first.ind2, indposbo);
      if (twoA1) e_fa1 = localMiter(e.first.ind1, e.second.facea, indposao, e.first.ind2);
      if (twoB1) e_fb1 = localMiter(e.first.ind1, e.second.faceb, e.first.ind2, indposbo);
      if (miterA1 && !twoA1 && fanf > 0)
        e_fa1 = inPlaneMiter(e.first.ind1, e.second.facea, indposao, e.first.ind2, e_fa1);
      if (miterB1 && !twoB1 && fbnf > 0)
        e_fb1 = inPlaneMiter(e.first.ind1, e.second.faceb, e.first.ind2, indposbo, e_fb1);
      e_fa1 *= r_corner[e.first.ind1];
      e_fb1 *= r_corner[e.first.ind1];
      if (dissolving) {
        const int oa = outerOf(e.second.facea), ob = outerOf(e.second.faceb);
        if (miterA1 && !twoA1)
          e_fa1 = applyFolds(oa, p1, p1 + e_fa1, baseNormalOf(oa).normalized()) - p1;
        if (miterB1 && !twoB1)
          e_fb1 = applyFolds(ob, p1, p1 + e_fb1, baseNormalOf(ob).normalized()) - p1;
      }

      indposao = facea[(e.second.posa + 2) % facean];
      indposai = facea[e.second.posa];

      indposbo = faceb[(e.second.posb + facebn - 1) % facebn];
      indposbi = faceb[(e.second.posb + 1) % facebn];

      Vector3d e_fa2 =
        (vertices_copy[indposao] - vertices_copy[facea[(e.second.posa + 1) % facean]]).normalized() *
        fanf;  // Face1 entfernte richtung
      Vector3d e_fa2p = (vertices_copy[indposai] - vertices_copy[facea[(e.second.posa + 1) % facean]]) *
                        fanf;  // Face1 entfernte richtung
                               //
      Vector3d e_fb2 =
        (vertices_copy[indposbo] - vertices_copy[faceb[(e.second.posb + 0) % facebn]]).normalized() *
        fbnf;  // Face2 entfernte Rcithung
      Vector3d e_fb2p = (vertices_copy[indposbi] - vertices_copy[faceb[(e.second.posb + 0) % facebn]]) *
                        fbnf;  // Face2 entfernte Rcithung

      //
      const bool miterA2 =
        corner_rounds[e.first.ind2].size() == 2 && list_included(corner_rounds[e.first.ind2], indposao);
      const bool miterB2 =
        corner_rounds[e.first.ind2].size() == 2 && list_included(corner_rounds[e.first.ind2], indposbo);
      if (corner_rounds[e.first.ind2].size() == 2) {
        double a = (e_fb2.cross(e_fa2)).dot(dir);
        double b = (fan.cross(fbn)).dot(e_fa2p) * fanf * fbnf;
        if (list_included(corner_rounds[e.first.ind2], indposao)) {
          double ang = (dir).dot(e_fa2.normalized());
          e_fa2 -= dir * fanf;
          if (a * b > 0) e_fa2 = -e_fa2 * fanf;
          e_fa2 /= sqrt(1 - ang * ang);
        } else {
          double sn = sharedSin(e.first.ind2, indposao);
          if (sn >= MIN_SIN_SETBACK) e_fa2 /= sn;
        }

        if (list_included(corner_rounds[e.first.ind2], indposbo)) {
          double ang = (dir).dot(e_fb2.normalized());
          e_fb2 -= dir * fbnf;
          if (a * b > 0) e_fb2 = -e_fb2 * fbnf;
          e_fb2 /= sqrt(1 - ang * ang);
        } else {
          double sn = sharedSin(e.first.ind2, indposbo);
          if (sn >= MIN_SIN_SETBACK) e_fb2 /= sn;
        }
      }

      if (corner_rounds[e.first.ind2].size() == 3) {
        if (-(fbn.cross(fan)).dot(e_fa2p) < 0 || -(fbn.cross(fan)).dot(e_fb2p) < 0) {
          if (-(e_fa2p.cross(e_fa2)).dot(fan) * fanf < 0) {
            e_fa2 = -e_fa2 * fanf + 2 * dir;
          }
          if (-(e_fb2p.cross(e_fb2)).dot(fbn) * fbnf > 0) {
            e_fb2 = -e_fb2 * fbnf + 2 * dir;
          }
        }
        if (/* -(fbn.cross(fan)).dot(e_fa2p) > 0 || */ -(fbn.cross(fan)).dot(e_fb2p) > 0) {
          if (-(e_fb2p.cross(e_fb2)).dot(fbn) * fbnf < 0 && (e_fb2p.cross(e_fa2)).dot(fan) * fanf > 0) {
            e_fa2 = -e_fa2 * fanf + 2 * dir;  // laengs links
          }
          if (-(e_fa2p.cross(e_fa2)).dot(fan) * fanf > 0 && (e_fa2p.cross(e_fb2)).dot(fbn) * fbnf < 0) {
            e_fb2 = -e_fb2 * fbnf + 2 * dir;
          }
        }
      }

      const bool twoA2 = miterA2 && useLocalMiter(e.first.ind2, e.second.facea, e.first.ind1, indposao);
      const bool twoB2 = miterB2 && useLocalMiter(e.first.ind2, e.second.faceb, indposbo, e.first.ind1);
      if (twoA2) e_fa2 = localMiter(e.first.ind2, e.second.facea, e.first.ind1, indposao);
      if (twoB2) e_fb2 = localMiter(e.first.ind2, e.second.faceb, indposbo, e.first.ind1);
      if (miterA2 && !twoA2 && fanf > 0)
        e_fa2 = inPlaneMiter(e.first.ind2, e.second.facea, e.first.ind1, indposao, e_fa2);
      if (miterB2 && !twoB2 && fbnf > 0)
        e_fb2 = inPlaneMiter(e.first.ind2, e.second.faceb, indposbo, e.first.ind1, e_fb2);
      e_fa2 *= r_corner[e.first.ind2];
      e_fb2 *= r_corner[e.first.ind2];
      if (dissolving) {
        const int oa = outerOf(e.second.facea), ob = outerOf(e.second.faceb);
        if (miterA2 && !twoA2)
          e_fa2 = applyFolds(oa, p2, p2 + e_fa2, baseNormalOf(oa).normalized()) - p2;
        if (miterB2 && !twoB2)
          e_fb2 = applyFolds(ob, p2, p2 + e_fb2, baseNormalOf(ob).normalized()) - p2;
      }

      // Calculate bezier patches
      // Quadratic Bezier with control point p (the original edge vertex):
      // B(f) = p + (1-f)^2 * e_a + f^2 * e_b. Endpoints are set exactly.
      auto bezierPoint = [](const Vector3d& p, const Vector3d& ea, const Vector3d& eb, double f) {
        if (f <= 0.0) return Vector3d(p + ea);
        if (f >= 1.0) return Vector3d(p + eb);
        return Vector3d(p + (1 - f) * (1 - f) * ea + f * f * eb);
      };
      for (int i = 0; i < bn; i++) {
        double f = (i == bn - 1) ? 1.0 : (double)i / (double)(bn - 1);  // from 0 to 1
        e.second.bez1.push_back(cornerVertex(e.first.ind1, bezierPoint(p1, e_fa1, e_fb1, f)));
        e.second.bez2.push_back(cornerVertex(e.first.ind2, bezierPoint(p2, e_fa2, e_fb2, f)));
      }
      s.pol = e.second.facea;  // laengsseite1
      s.search = e.first.ind1;
      s.replace = {e.second.bez1[0]};
      sp.push_back(s);
      s.pol = e.second.facea;  // laengsseite1
      s.search = e.first.ind2;
      s.replace = {e.second.bez2[0]};
      sp.push_back(s);

      s.pol = e.second.faceb;  // laengsseite2
      s.search = e.first.ind2;
      s.replace = {e.second.bez2[bn - 1]};
      sp.push_back(s);
      s.pol = e.second.faceb;  // laengsseite2
      s.search = e.first.ind1;
      s.replace = {e.second.bez1[bn - 1]};
      sp.push_back(s);

      // stirnseite 1
      if (corner_rounds[e.first.ind1].size() == 1) {
        for (size_t i = 0; i < polinds[e.first.ind1].size(); i++) {
          int faceid = polinds[e.first.ind1][i];
          if (faceid == e.second.facea) continue;
          if (faceid == e.second.faceb) continue;
          s.pol = faceid;  // stirnseite1
          s.search = e.first.ind1;
          s.replace = {e.second.bez1};
          std::reverse(s.replace.begin(), s.replace.end());
          sp.push_back(s);
        }
      }

      // stirnseite2
      if (corner_rounds[e.first.ind2].size() == 1) {
        for (size_t i = 0; i < polinds[e.first.ind2].size(); i++) {
          int faceid = polinds[e.first.ind2][i];
          if (faceid == e.second.facea) continue;
          if (faceid == e.second.faceb) continue;
          s.pol = faceid;  // stirnseite2
          s.search = e.first.ind2;
          s.replace = {e.second.bez2};
          sp.push_back(s);
        }
      }
      //     printf("\nNum=%d\n",debug);
      //     printf("P : %g/%g/%g EA: %g/%g/%g EB %g/%g/%g\n",p1[0], p1[1], p1[2], e_fa1[0], e_fa1[1],
      //     e_fa1[2], e_fb1[0], e_fb1[1], e_fb1[2]); printf("P : %g/%g/%g EA: %g/%g/%g EB
      //     %g/%g/%g\n",p2[0], p2[1], p2[2], e_fa2[0], e_fa2[1], e_fa2[2], e_fb2[0], e_fb2[1],
      //     e_fb2[2]);
    }
  }
  // copy modified faces
  std::vector<IndexedFace> newfaces;
  for (size_t i = 0; i < merged.size(); i++) {
    const IndexedFace& face = merged[i];
    IndexedFace newface;
    for (size_t j = 0; j < face.size(); j++) {
      int ind = face[j];
      newface.push_back(ind);
    }
    int fn = newface.size();
    // does newface need any mods ?
    for (size_t j = 0; j < sp.size(); j++) {  // TODO effektiver, sp sortiren und 0 groesser machen
      if ((size_t)sp[j].pol == i) {
        int needle = sp[j].search;
        for (int k = 0; k < fn; k++) {  // all possible shifts
          if (newface[k] == needle) {
            // match bei shift k gefunden
            IndexedFace tmp = sp[j].replace;
            for (int l = 0; l < fn - 1; l++) {
              tmp.push_back(newface[(k + 1 + l) % fn]);
            }
            newface = tmp;
            fn = newface.size();
            break;
          }
        }
      }
    }

    newfaces.push_back(newface);
  }
  std::vector<Vector3d> vertices;
  builder.copyVertices(vertices);
  std::vector<Vector3f> verticesFloat;
  for (const auto& v : vertices) verticesFloat.push_back(v.cast<float>());

  for (size_t i = 0; i < newfaces.size(); i++) {
    // tessellate first with holes // search all holes
    if (faceParents[i] != -1) continue;
    if (newfaces[i].size() < 3) continue;
    std::vector<IndexedFace> faces;
    faces.push_back(newfaces[i]);
    for (size_t j = 0; j < newfaces.size(); j++) {
      if ((size_t)faceParents[j] != i) continue;
      if (newfaces[j].size() < 3) continue;  // degenerate hole: skip, don't break indexing
      faces.push_back(newfaces[j]);
    }
    //    if(faces.size() >1 ) continue;
    std::vector<IndexedTriangle> triangles;
    Vector3f norm(newnormals[i][0], newnormals[i][1], newnormals[i][2]);
    GeometryUtils::tessellatePolygonWithHoles(verticesFloat, faces, triangles, &norm);
    for (const auto& t : triangles) {
      builder.appendPolygon({t[0], t[1], t[2]});
    }
  }

  // add Rounded edges
  for (auto& e : edge_db) {
    if (e.second.sel == 1) {
      // now create the faces
      for (int i = 0; i < bn - 1; i++) {
        builder.appendPolygon(
          {e.second.bez1[i], e.second.bez1[i + 1], e.second.bez2[i + 1], e.second.bez2[i]});
      }
    }
  }
  // add missing 3 corner patches
  //
  for (size_t i = 0; i < vertices_copy.size(); i++) {
    if (corner_rounds[i].size() > 3) {
      printf("corner %ld not possible\n", i);
    } else if (corner_rounds[i].size() == 3) {
      // now get the right ordering of corner_rounds[i]
      IndexedFace face[3];
      Vector3d facenorm[3];
      for (int j = 0; j < 3; j++) {
        face[j] = merged[polinds[i][j]];
        facenorm[j] = calcTriangleNormal(vertices_copy, face[j]).head<3>();
        if (faceParents[polinds[i][j]] != -1) facenorm[j] = -facenorm[j];
      }

      int facebeg[3];
      int faceend[3];
      for (int j = 0; j < 3; j++) {
        facebeg[j] = face[j][(polposs[i][j] + face[j].size() - 1) % face[j].size()];
        faceend[j] = face[j][(polposs[i][j] + 1) % face[j].size()];
      }

      std::vector<int> angle;
      std::vector<Vector3d> dir;
      Vector3d x;
      if (faceend[0] == facebeg[1]) {  // 0,1,2
        x = vertices_copy[faceend[1]] - vertices_copy[i];
        dir.push_back(x.normalized() * r_);
        angle.push_back(
          (facenorm[1].cross(facenorm[2])).dot(vertices_copy[faceend[1]] - vertices_copy[i]) > 0 ? 1
                                                                                                 : -1);
        x = vertices_copy[faceend[2]] - vertices_copy[i];
        dir.push_back(x.normalized() * r_);
        angle.push_back(
          (facenorm[2].cross(facenorm[0])).dot(vertices_copy[faceend[2]] - vertices_copy[i]) > 0 ? 1
                                                                                                 : -1);
        x = vertices_copy[faceend[0]] - vertices_copy[i];
        dir.push_back(x.normalized() * r_);
        angle.push_back(
          (facenorm[0].cross(facenorm[1])).dot(vertices_copy[faceend[0]] - vertices_copy[i]) > 0 ? 1
                                                                                                 : -1);
      } else if (faceend[0] == facebeg[2]) {
        x = vertices_copy[faceend[2]] - vertices_copy[i];
        dir.push_back(x.normalized() * r_);
        angle.push_back(
          (facenorm[2].cross(facenorm[1])).dot(vertices_copy[faceend[2]] - vertices_copy[i]) > 0 ? 1
                                                                                                 : -1);
        x = vertices_copy[faceend[0]] - vertices_copy[i];
        dir.push_back(x.normalized() * r_);
        angle.push_back(
          (facenorm[0].cross(facenorm[2])).dot(vertices_copy[faceend[0]] - vertices_copy[i]) > 0 ? 1
                                                                                                 : -1);
        x = vertices_copy[faceend[1]] - vertices_copy[i];
        dir.push_back(x.normalized() * r_);
        angle.push_back(
          (facenorm[1].cross(facenorm[0])).dot(vertices_copy[faceend[1]] - vertices_copy[i]) > 0 ? 1
                                                                                                 : -1);
      } else assert(0);
      int conc1 = -1, conc2 = -1, conc3 = -1;
      int dirshift = -1;
      Vector3d pdir[3];
      if (angle[0] == -1 && angle[1] == -1 && angle[2] == -1) {
        dirshift = 0;
        conc1 = 0;
        conc2 = 0;
        conc3 = 1;
      }
      if (angle[0] == -1 && angle[1] == -1 && angle[2] == 1) {
        dirshift = 0;
        conc1 = 0;
        conc2 = 1;
        conc3 = 0;
      }
      if (angle[0] == -1 && angle[1] == 1 && angle[2] == -1) {
        dirshift = 2;
        conc1 = 0;
        conc2 = 1;
        conc3 = 0;
      }
      if (angle[0] == -1 && angle[1] == 1 && angle[2] == 1) {
        dirshift = 1;
        conc1 = 1;
        conc2 = 0;
        conc3 = 0;
      }
      if (angle[0] == 1 && angle[1] == -1 && angle[2] == -1) {
        dirshift = 1;
        conc1 = 0;
        conc2 = 1;
        conc3 = 0;
      }
      if (angle[0] == 1 && angle[1] == -1 && angle[2] == 1) {
        dirshift = 2;
        conc1 = 1;
        conc2 = 0;
        conc3 = 0;
      }
      if (angle[0] == 1 && angle[1] == 1 && angle[2] == -1) {
        dirshift = 0;
        conc1 = 1;
        conc2 = 0;
        conc3 = 0;
      }
      if (angle[0] == 1 && angle[1] == 1 && angle[2] == 1) {
        dirshift = 0;
        conc1 = 0;
        conc2 = 0;
        conc3 = 0;
      }
      if (dirshift != -1) {
        for (int i = 0; i < 3; i++) {
          pdir[i] = -dir[(i + dirshift) % 3];
        }
        bezier_patch(builder, ps->vertices[i] - pdir[0] - pdir[1] - pdir[2], pdir, conc1, conc2, conc3,
                     bn);
      }
    }
  }
  //
  auto result = builder.build();

  // Two non-planar polygons meeting at a pass-through vertex can both be
  // tessellated with the same triangle, once in each orientation: a fin of
  // zero volume. Drop such pairs.
  if (result) {
    std::map<std::array<int, 3>, std::vector<size_t>> tri_of;
    for (size_t i = 0; i < result->indices.size(); i++) {
      const auto& t = result->indices[i];
      if (t.size() != 3) continue;
      std::array<int, 3> k{t[0], t[1], t[2]};
      std::sort(k.begin(), k.end());
      tri_of[k].push_back(i);
    }
    auto orient = [&](size_t i) {  // +1 / -1: cyclic order relative to sorted
      const auto& t = result->indices[i];
      const int m = std::min_element(t.begin(), t.end()) - t.begin();
      return t[(m + 1) % 3] < t[(m + 2) % 3] ? 1 : -1;
    };
    std::vector<bool> drop(result->indices.size(), false);
    for (const auto& [k, list] : tri_of) {
      std::vector<size_t> pos, neg;
      for (size_t i : list) (orient(i) > 0 ? pos : neg).push_back(i);
      for (size_t q = 0; q < std::min(pos.size(), neg.size()); q++) drop[pos[q]] = drop[neg[q]] = true;
    }
    if (std::find(drop.begin(), drop.end(), true) != drop.end()) {
      const bool colored = result->color_indices.size() == result->indices.size();
      std::vector<IndexedFace> kept;
      std::vector<int32_t> kept_colors;
      for (size_t i = 0; i < result->indices.size(); i++) {
        if (drop[i]) continue;
        kept.push_back(result->indices[i]);
        if (colored) kept_colors.push_back(result->color_indices[i]);
      }
      result->indices = std::move(kept);
      if (colored) result->color_indices = std::move(kept_colors);
    }
  }

  return result;
}

std::unique_ptr<const Geometry> FilletNode::createGeometry() const
{
  std::shared_ptr<const PolySet> ps;
  std::shared_ptr<PolySet> ps_merged;
  if (this->children.size() >= 1) {
    ps = childToPolySet(this->children[0]);
    if (ps == nullptr) return std::unique_ptr<PolySet>();

    ps_merged = std::make_shared<PolySet>(*ps);

    std::vector<Vector4d> normals = calcTriangleNormals(ps->vertices, ps->indices);
    std::vector<int> faceParents;
    std::vector<Vector4d> newnormals;
    ps_merged->indices = mergeTriangles(ps->indices, normals, newnormals, faceParents, ps->vertices);

  } else return std::unique_ptr<PolySet>();

  FilletEdgeSelector edge_sel = nullptr;  // no mask: every edge is a candidate (minang still filters)
  if (this->children.size() >= 2) {
    std::shared_ptr<const PolySet> sel = childToPolySet(this->children[1]);
    if (sel == nullptr) {
      edge_sel = [](int, int) { return false; };  // unusable mask: select nothing
    } else {
      std::shared_ptr<const PolySet> mask = PolySetUtils::tessellate_faces(*sel);
      std::shared_ptr<const PolySet> obj = ps_merged;
      if (this->selmode == FilletSelMode::Corners) {
        // An edge is selected when the mask covers both of its corners.
        auto corner_in = std::make_shared<std::vector<bool>>();
        for (const auto& v : obj->vertices) corner_in->push_back(mask->point_inside(v));
        edge_sel = [corner_in](int a, int b) { return (*corner_in)[a] && (*corner_in)[b]; };
      } else {
        // An edge is selected when the mask covers its midpoint.
        edge_sel = [mask, obj](int a, int b) {
          return mask->point_inside(0.5 * (obj->vertices[a] + obj->vertices[b]));
        };
      }
    }
  }
  return createFilletInt(ps_merged, edge_sel, this->r, this->fn, this->minang, 0);
}
