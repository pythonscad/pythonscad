#include "MeshSdf.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <tuple>
#include <utility>

namespace {

constexpr int kLeafSize = 4;
constexpr int kStackSize = 64;  // median split => depth <= log2(N) + 1

using Key = std::tuple<double, double, double>;

double angleAt(const Eigen::Vector3d& p, const Eigen::Vector3d& q, const Eigen::Vector3d& r)
{
  // interior angle at p of triangle (p, q, r)
  const Eigen::Vector3d u = q - p, v = r - p;
  return std::atan2(u.cross(v).norm(), u.dot(v));
}

// FNV-1a, deterministic across platforms
void hashBytes(uint64_t& h, const void *data, size_t len)
{
  const auto *p = static_cast<const unsigned char *>(data);
  for (size_t i = 0; i < len; i++) {
    h ^= p[i];
    h *= 1099511628211ull;
  }
}

}  // namespace

MeshSdf::MeshSdf(const std::vector<Eigen::Vector3d>& vertices,
                 const std::vector<std::array<int, 3>>& triangles)
{
  contentHash = 14695981039346656037ull;
  for (const auto& v : vertices) {
    double c[3] = {v[0] + 0.0, v[1] + 0.0, v[2] + 0.0};  // +0.0 maps -0.0 to 0.0
    hashBytes(contentHash, c, sizeof(c));
  }
  for (const auto& t : triangles) {
    int32_t idx[3] = {t[0], t[1], t[2]};
    hashBytes(contentHash, idx, sizeof(idx));
  }

  // Weld vertices with identical coordinates, so adjacency (and therefore the
  // edge/vertex pseudonormals) does not depend on how the mesh was indexed.
  std::map<Key, int> weld;
  std::vector<int> remap(vertices.size());
  std::vector<Eigen::Vector3d> pts;
  for (size_t i = 0; i < vertices.size(); i++) {
    const auto& v = vertices[i];
    auto [it, inserted] = weld.emplace(Key(v[0], v[1], v[2]), (int)pts.size());
    if (inserted) pts.push_back(v);
    remap[i] = it->second;
  }

  // Scale for the degeneracy test
  Eigen::Vector3d lo = Eigen::Vector3d::Constant(std::numeric_limits<double>::max());
  Eigen::Vector3d hi = -lo;
  for (const auto& p : pts) {
    lo = lo.cwiseMin(p);
    hi = hi.cwiseMax(p);
  }
  const double diag = pts.empty() ? 0.0 : (hi - lo).norm();
  const double minArea2 = std::pow(1e-12 * diag * diag, 2);

  std::map<std::pair<int, int>, int> edgeIndex;
  double volume = 0;
  for (const auto& t : triangles) {
    if (t[0] < 0 || t[1] < 0 || t[2] < 0) continue;
    if ((size_t)t[0] >= vertices.size() || (size_t)t[1] >= vertices.size() ||
        (size_t)t[2] >= vertices.size())
      continue;
    std::array<int, 3> v = {remap[t[0]], remap[t[1]], remap[t[2]]};
    if (v[0] == v[1] || v[1] == v[2] || v[2] == v[0]) continue;
    Tri tri;
    tri.a = pts[v[0]];
    tri.b = pts[v[1]];
    tri.c = pts[v[2]];
    const Eigen::Vector3d cr = (tri.b - tri.a).cross(tri.c - tri.a);
    if (cr.squaredNorm() <= minArea2) continue;  // degenerate, contributes nothing
    tri.v = v;
    tri.n = (int)faceNormals.size();
    faceNormals.push_back(cr.normalized());
    volume += tri.a.dot(tri.b.cross(tri.c));
    for (int k = 0; k < 3; k++) {
      std::pair<int, int> key = std::minmax(v[k], v[(k + 1) % 3]);
      auto [it, inserted] = edgeIndex.emplace(key, (int)edgeIndex.size());
      tri.e[k] = it->second;
    }
    tris.push_back(tri);
  }

  // Orientation: outward normals are expected. Flip if the mesh is inside-out.
  if (volume < 0)
    for (auto& n : faceNormals) n = -n;

  // Pseudonormals: edges = sum of adjacent face normals,
  // vertices = angle-weighted sum of incident face normals.
  edgeNormals.assign(edgeIndex.size(), Eigen::Vector3d::Zero());
  vertexNormals.assign(pts.size(), Eigen::Vector3d::Zero());
  for (const auto& t : tris) {
    const Eigen::Vector3d& n = faceNormals[t.n];
    for (int k = 0; k < 3; k++) edgeNormals[t.e[k]] += n;
    vertexNormals[t.v[0]] += angleAt(t.a, t.b, t.c) * n;
    vertexNormals[t.v[1]] += angleAt(t.b, t.c, t.a) * n;
    vertexNormals[t.v[2]] += angleAt(t.c, t.a, t.b) * n;
  }
  for (auto& n : edgeNormals)
    if (n.squaredNorm() > 0) n.normalize();
  for (auto& n : vertexNormals)
    if (n.squaredNorm() > 0) n.normalize();

  if (tris.empty()) return;

  // BVH
  std::vector<Eigen::Vector3d> centroids(tris.size());
  std::vector<int> order(tris.size());
  for (size_t i = 0; i < tris.size(); i++) {
    centroids[i] = (tris[i].a + tris[i].b + tris[i].c) / 3.0;
    order[i] = (int)i;
  }
  nodes.reserve(2 * tris.size() / kLeafSize + 2);
  build(order, centroids, 0, (int)tris.size());

  // Store triangles in leaf order, so a leaf is a contiguous range
  std::vector<Tri> sorted;
  sorted.reserve(tris.size());
  for (int i : order) sorted.push_back(tris[i]);
  tris.swap(sorted);
}

int MeshSdf::build(std::vector<int>& order, const std::vector<Eigen::Vector3d>& centroids, int begin,
                   int end)
{
  const int ni = (int)nodes.size();
  nodes.emplace_back();

  Eigen::Vector3d lo = Eigen::Vector3d::Constant(std::numeric_limits<double>::max());
  Eigen::Vector3d hi = -lo;
  Eigen::Vector3d clo = lo, chi = hi;
  for (int i = begin; i < end; i++) {
    const Tri& t = tris[order[i]];
    lo = lo.cwiseMin(t.a).cwiseMin(t.b).cwiseMin(t.c);
    hi = hi.cwiseMax(t.a).cwiseMax(t.b).cwiseMax(t.c);
    clo = clo.cwiseMin(centroids[order[i]]);
    chi = chi.cwiseMax(centroids[order[i]]);
  }
  nodes[ni].lo = lo;
  nodes[ni].hi = hi;

  if (end - begin <= kLeafSize) {
    nodes[ni].first = begin;
    nodes[ni].count = end - begin;
    return ni;
  }

  int axis;
  (chi - clo).maxCoeff(&axis);
  const int mid = (begin + end) / 2;
  std::nth_element(order.begin() + begin, order.begin() + mid, order.begin() + end,
                   [&](int x, int y) { return centroids[x][axis] < centroids[y][axis]; });

  build(order, centroids, begin, mid);  // left child == ni + 1
  const int right = build(order, centroids, mid, end);
  nodes[ni].right = right;
  return ni;
}

double MeshSdf::boxDistance2(const Eigen::Vector3d& p, const Node& n)
{
  const Eigen::Vector3d d = (n.lo - p).cwiseMax(p - n.hi).cwiseMax(0.0);
  return d.squaredNorm();
}

// Ericson, Real-Time Collision Detection, 5.1.5, extended by the feature id
Eigen::Vector3d MeshSdf::closestOnTriangle(const Eigen::Vector3d& p, const Tri& t, Feature& f)
{
  const Eigen::Vector3d& a = t.a;
  const Eigen::Vector3d& b = t.b;
  const Eigen::Vector3d& c = t.c;
  const Eigen::Vector3d ab = b - a, ac = c - a, ap = p - a;
  const double d1 = ab.dot(ap), d2 = ac.dot(ap);
  if (d1 <= 0 && d2 <= 0) {
    f = VERT0;
    return a;
  }

  const Eigen::Vector3d bp = p - b;
  const double d3 = ab.dot(bp), d4 = ac.dot(bp);
  if (d3 >= 0 && d4 <= d3) {
    f = VERT1;
    return b;
  }

  const double vc = d1 * d4 - d3 * d2;
  if (vc <= 0 && d1 >= 0 && d3 <= 0) {
    f = EDGE01;
    return a + (d1 / (d1 - d3)) * ab;
  }

  const Eigen::Vector3d cp = p - c;
  const double d5 = ab.dot(cp), d6 = ac.dot(cp);
  if (d6 >= 0 && d5 <= d6) {
    f = VERT2;
    return c;
  }

  const double vb = d5 * d2 - d1 * d6;
  if (vb <= 0 && d2 >= 0 && d6 <= 0) {
    f = EDGE20;
    return a + (d2 / (d2 - d6)) * ac;
  }

  const double va = d3 * d6 - d5 * d4;
  if (va <= 0 && (d4 - d3) >= 0 && (d5 - d6) >= 0) {
    f = EDGE12;
    return b + ((d4 - d3) / ((d4 - d3) + (d5 - d6))) * (c - b);
  }

  f = FACE;
  const double denom = 1.0 / (va + vb + vc);
  return a + ab * (vb * denom) + ac * (vc * denom);
}

const Eigen::Vector3d& MeshSdf::pseudoNormal(const Tri& t, Feature f) const
{
  switch (f) {
  case VERT0:  return vertexNormals[t.v[0]];
  case VERT1:  return vertexNormals[t.v[1]];
  case VERT2:  return vertexNormals[t.v[2]];
  case EDGE01: return edgeNormals[t.e[0]];
  case EDGE12: return edgeNormals[t.e[1]];
  case EDGE20: return edgeNormals[t.e[2]];
  default:     return faceNormals[t.n];
  }
}

MeshSdf::Result MeshSdf::query(const Eigen::Vector3d& p, int hint) const
{
  Result r;
  if (tris.empty()) {
    r.distance = std::numeric_limits<double>::max();
    r.closest = p;
    r.gradient = Eigen::Vector3d::UnitZ();
    return r;
  }

  double best2 = std::numeric_limits<double>::infinity();
  int bestTri = -1;
  Feature bestFeature = FACE;
  Eigen::Vector3d bestPoint = p;

  auto test = [&](int ti) {
    Feature f;
    const Eigen::Vector3d q = closestOnTriangle(p, tris[ti], f);
    const double d2 = (p - q).squaredNorm();
    if (d2 < best2) {
      best2 = d2;
      bestTri = ti;
      bestFeature = f;
      bestPoint = q;
    }
  };

  // Warm start: the previous closest triangle gives a tight upper bound
  if (hint >= 0 && hint < (int)tris.size()) test(hint);

  int stack[kStackSize];
  int sp = 0;
  stack[sp++] = 0;
  while (sp > 0) {
    const Node& n = nodes[stack[--sp]];
    if (boxDistance2(p, n) >= best2) continue;
    if (n.count > 0) {
      for (int i = n.first; i < n.first + n.count; i++) test(i);
      continue;
    }
    const int l = (int)(&n - nodes.data()) + 1;
    const int rr = n.right;
    const double dl = boxDistance2(p, nodes[l]);
    const double dr = boxDistance2(p, nodes[rr]);
    // push the farther child first, so the nearer one is visited first
    if (dl < dr) {
      if (dr < best2) stack[sp++] = rr;
      if (dl < best2) stack[sp++] = l;
    } else {
      if (dl < best2) stack[sp++] = l;
      if (dr < best2) stack[sp++] = rr;
    }
  }

  const Tri& t = tris[bestTri];
  const Eigen::Vector3d& pn = pseudoNormal(t, bestFeature);
  const Eigen::Vector3d diff = p - bestPoint;
  const double dist = std::sqrt(best2);
  const double sign = diff.dot(pn) >= 0 ? 1.0 : -1.0;

  r.distance = sign * dist;
  r.closest = bestPoint;
  r.triangle = bestTri;
  if (dist > 1e-12) r.gradient = (sign / dist) * diff;
  else r.gradient = pn.squaredNorm() > 0 ? pn : faceNormals[t.n];
  return r;
}
