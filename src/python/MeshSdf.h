
#pragma once

#include <Eigen/Core>
#include <Eigen/Geometry>

#include <array>
#include <cstdint>
#include <vector>

/*
 * Exact signed distance field of a closed, oriented triangle mesh.
 *
 * - Closest-point queries are accelerated by a BVH (AABB tree) over the
 *   triangles: subtrees whose bounding box is farther away than the best
 *   distance found so far are skipped.
 * - The closest point on each triangle is computed exactly (Ericson,
 *   "Real-Time Collision Detection", 5.1.5) together with the feature it
 *   lies on (face, edge or vertex).
 * - The sign comes from the angle-weighted pseudonormal of that feature
 *   (Baerentzen & Aanaes 2005), which is correct for manifold meshes even at
 *   edges and corners, where a plain face normal fails.
 * - query() accepts a triangle hint from a previous, nearby query. Because
 *   an SDF is 1-Lipschitz, the old closest triangle gives a tight upper bound
 *   right away, so most of the tree is culled on the first box test.
 *
 * Negative values are inside, positive values outside. The mesh orientation
 * is detected from its signed volume, so CW and CCW meshes both work.
 */
class MeshSdf
{
public:
  struct Result {
    double distance = 0;       // signed distance, < 0 inside
    Eigen::Vector3d closest;   // closest point on the surface
    Eigen::Vector3d gradient;  // unit gradient of the SDF at the query point
    int triangle = -1;         // closest triangle, usable as hint for the next query
  };

  MeshSdf(const std::vector<Eigen::Vector3d>& vertices,
          const std::vector<std::array<int, 3>>& triangles);

  bool empty() const { return tris.empty(); }
  size_t numTriangles() const { return tris.size(); }
  // 64-bit content hash of the input mesh, e.g. for cache keys
  uint64_t hash() const { return contentHash; }

  Result query(const Eigen::Vector3d& p, int hint = -1) const;
  double distance(const Eigen::Vector3d& p, int hint = -1) const { return query(p, hint).distance; }

private:
  enum Feature : uint8_t { FACE = 0, VERT0, VERT1, VERT2, EDGE01, EDGE12, EDGE20 };

  struct Tri {
    Eigen::Vector3d a, b, c;
    int n;                 // index into faceNormals
    std::array<int, 3> v;  // vertex indices (pseudonormals of a, b, c)
    std::array<int, 3> e;  // edge indices (pseudonormals of ab, bc, ca)
  };

  struct Node {
    Eigen::Vector3d lo, hi;
    int first = 0;  // leaf: first triangle
    int count = 0;  // leaf: number of triangles, inner node: 0
    int right = 0;  // inner node: right child (left child is this index + 1)
  };

  static Eigen::Vector3d closestOnTriangle(const Eigen::Vector3d& p, const Tri& t, Feature& f);
  static double boxDistance2(const Eigen::Vector3d& p, const Node& n);
  int build(std::vector<int>& order, const std::vector<Eigen::Vector3d>& centroids, int begin, int end);
  const Eigen::Vector3d& pseudoNormal(const Tri& t, Feature f) const;

  std::vector<Tri> tris;
  std::vector<Node> nodes;
  std::vector<Eigen::Vector3d> faceNormals;
  std::vector<Eigen::Vector3d> edgeNormals;
  std::vector<Eigen::Vector3d> vertexNormals;
  uint64_t contentHash = 0;
};
