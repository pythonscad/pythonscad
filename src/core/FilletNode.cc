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
                                                std::vector<bool> corner_selected, double r_, int bn,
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
    int p, q;               // dissolved edge, p->q as seen from the growing polygon
    Vector3d nNear, nFar;   // tile normals on the near / far side of it
  };
  std::vector<std::vector<Fold>> foldsOf;  // per merged polygon, in merge order
  std::vector<Vector3d> baseNormal;        // normal of the tile a polygon started as
  std::map<std::pair<int, int>, Vector3d> edgeNormal;  // directed edge -> normal of its tile
  bool dissolving = false;
  const double cos_maxgrow = cos(60.0 * M_PI / 180.0);

  auto isSelected = [&](int v) {
    return v >= 0 && v < static_cast<int>(corner_selected.size()) && corner_selected[v];
  };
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
    const Vector3d ax = (std::fabs(nn[0]) < 0.9 ? Vector3d(1, 0, 0) : Vector3d(0, 1, 0)).cross(nn).normalized();
    const Vector3d ay = nn.cross(ax);
    auto P2 = [&](const Vector3d& x) { return Vector2d(x.dot(ax), x.dot(ay)); };
    const Vector2d pm = P2(m), pf = P2(from);
    bool inside = false;
    for (int i = 0, j = n - 1; i < n; j = i++) {
      const Vector2d a = P2(vertices_copy[f[i]]), b = P2(vertices_copy[f[j]]);
      if ((a.y() > pm.y()) != (b.y() > pm.y()) && pm.x() < (b.x() - a.x()) * (pm.y() - a.y()) / (b.y() - a.y()) + a.x())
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
    auto seamEdge = [&](int i) { return isSelected(f[i]) && isSelected(f[(i + 1) % n]); };
    if (inside) {
      double dmin = 1e30;
      for (int i = 0; i < n; i++)
        if (!seamEdge(i)) dmin = std::min(dmin, segDist(P2(vertices_copy[f[i]]), P2(vertices_copy[f[(i + 1) % n]]), pm));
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

  // Merge the neighbour across edge p->q into polygon fi.
  auto growAcross = [&](int fi, int p, int q, const std::vector<bool>& has_hole) {
    if (isSelected(p) || isSelected(q)) return false;
    int ni = -1;
    for (size_t k = 0; k < polinds[q].size(); k++) {
      const int gi = polinds[q][k];
      const auto& g = merged[gi];
      const int n = g.size(), j = polposs[q][k];
      if (g[(j + 1) % n] == p) ni = gi;
    }
    if (ni < 0 || ni == fi || faceParents[ni] != -1 || has_hole[ni]) return false;
    for (int vtx : merged[ni])
      if (isSelected(vtx)) return false;  // only plain surface tiles get swallowed
    const Vector3d nNear = normalOfEdge(fi, p, q), nFar = normalOfEdge(ni, q, p);
    if (nNear.normalized().dot(nFar.normalized()) < cos_minang) return false;  // feature edge
    if (nFar.normalized().dot(baseNormalOf(fi).normalized()) < cos_maxgrow) return false;
    IndexedFace grown;
    if (!mergeAcross(merged[fi], merged[ni], p, grown)) return false;

    if (!dissolving) {
      dissolving = true;
      foldsOf.assign(merged.size(), {});
      baseNormal.clear();
      for (const auto& f : merged) baseNormal.push_back(polyNormal(f));
    }
    for (int k : {fi, ni}) {
      const auto& f = merged[k];
      for (size_t j = 0; j < f.size(); j++) edgeNormal.emplace(std::make_pair(f[j], f[(j + 1) % f.size()]), normalOfEdge(k, f[j], f[(j + 1) % f.size()]));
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

    // which rounded edges in a corner coner_rounds[vert]=[other_verts]
    corner_rounds.clear();
    for (size_t i = 0; i < vertices_copy.size(); i++) corner_rounds.push_back(empty);

    for (auto& e : edge_db) {
      if (corner_selected[e.first.ind1] && corner_selected[e.first.ind2]) {
        assert(e.second.facea >= 0);
        assert(e.second.faceb >= 0);
        auto& facea = merged[e.second.facea];
        auto& faceb = merged[e.second.faceb];
        Vector3d fan = calcTriangleNormal(vertices_copy, facea).head<3>();
        Vector3d fbn = calcTriangleNormal(vertices_copy, faceb).head<3>();
        double d = fan.dot(fbn);
        e.second.sel = 0;
        if (d >= cos_minang) continue;  // dont create facets when the angle conner is too small
        if (polinds[e.first.ind1].size() != 3) continue;  // start must be 3edge corner
        if (polinds[e.first.ind2].size() != 3) continue;  // start must be 3edge corner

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
          Vector3d m = predictFoot(v, a, b, nb, std::fabs(r_));
          m = applyFolds(outer, vertices_copy[v], m, nb);
          int ep, eq;
          if (footOutside(outer, vertices_copy[v], m, ep, eq) && growAcross(outer, ep, eq, has_hole)) {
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
    const int others[2][2] = {
      {facea[(e.second.posa + na - 1) % na], faceb[(e.second.posb + 2) % nb]},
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
        const double frac = far_is_fillet ? MAX_SETBACK_FRACTION_SHARED : MAX_SETBACK_FRACTION_FREE;
        const double allowed = frac * len * sn;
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
          const Vector3d m = applyFolds(outer, vertices_copy[v], predictFoot(v, a, b, nb, radius), nb);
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
      const bool miterA1 = corner_rounds[e.first.ind1].size() == 2 && list_included(corner_rounds[e.first.ind1], indposao);
      const bool miterB1 = corner_rounds[e.first.ind1].size() == 2 && list_included(corner_rounds[e.first.ind1], indposbo);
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
      e_fa1 *= r_corner[e.first.ind1];
      e_fb1 *= r_corner[e.first.ind1];
      if (dissolving) {
        const int oa = outerOf(e.second.facea), ob = outerOf(e.second.faceb);
        if (miterA1) e_fa1 = applyFolds(oa, p1, p1 + e_fa1, baseNormalOf(oa).normalized()) - p1;
        if (miterB1) e_fb1 = applyFolds(ob, p1, p1 + e_fb1, baseNormalOf(ob).normalized()) - p1;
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
      const bool miterA2 = corner_rounds[e.first.ind2].size() == 2 && list_included(corner_rounds[e.first.ind2], indposao);
      const bool miterB2 = corner_rounds[e.first.ind2].size() == 2 && list_included(corner_rounds[e.first.ind2], indposbo);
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

      e_fa2 *= r_corner[e.first.ind2];
      e_fb2 *= r_corner[e.first.ind2];
      if (dissolving) {
        const int oa = outerOf(e.second.facea), ob = outerOf(e.second.faceb);
        if (miterA2) e_fa2 = applyFolds(oa, p2, p2 + e_fa2, baseNormalOf(oa).normalized()) - p2;
        if (miterB2) e_fb2 = applyFolds(ob, p2, p2 + e_fb2, baseNormalOf(ob).normalized()) - p2;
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

  return result;
}

std::unique_ptr<const Geometry> FilletNode::createGeometry() const
{
  std::shared_ptr<const PolySet> ps;
  std::shared_ptr<PolySet> ps_merged;
  std::vector<bool> corner_selected;
  if (this->children.size() >= 1) {
    ps = childToPolySet(this->children[0]);
    if (ps == nullptr) return std::unique_ptr<PolySet>();

    ps_merged = std::make_shared<PolySet>(*ps);

    std::vector<Vector4d> normals = calcTriangleNormals(ps->vertices, ps->indices);
    std::vector<int> faceParents;
    std::vector<Vector4d> newnormals;
    ps_merged->indices = mergeTriangles(ps->indices, normals, newnormals, faceParents, ps->vertices);

  } else return std::unique_ptr<PolySet>();
  if (this->children.size() >= 2) {
    std::shared_ptr<const PolySet> sel = childToPolySet(this->children[1]);
    if (sel != nullptr) {
      auto sel_tess = PolySetUtils::tessellate_faces(*sel);
      for (size_t i = 0; i < ps_merged->vertices.size(); i++) {
        corner_selected.push_back(sel_tess->point_inside(ps_merged->vertices[i]));
      }
    }

  } else {
    for (size_t i = 0; i < ps_merged->vertices.size(); i++) corner_selected.push_back(true);
  }
  return createFilletInt(ps_merged, corner_selected, this->r, this->fn, this->minang, 0);
}
