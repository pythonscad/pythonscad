#pragma once

#include "core/node.h"
#include "Value.h"
#include <linalg.h>
#include "PolySet.h"

#ifdef ENABLE_PYTHON
#include <Python.h>
#endif
#include <libfive.h>
#include "libfive/oracle/oracle_clause.hpp"
#include "libfive/oracle/oracle_storage.hpp"

#ifdef ENABLE_PYTHON
PyObject *ifrep(const std::shared_ptr<const PolySet>& ps);
#endif

#include "MeshSdf.h"

#include <cstdio>
#include <memory>

// libfive oracle that evaluates the exact signed distance of a triangle mesh
class OpenSCADOracle : public libfive::OracleStorage<LIBFIVE_EVAL_ARRAY_SIZE>
{
public:
  explicit OpenSCADOracle(std::shared_ptr<const MeshSdf> sdf);
  void evalInterval(libfive::Interval& out) override;
  void evalPoint(float& out, size_t index = 0) override;
  void checkAmbiguous(
    Eigen::Block<Eigen::Array<bool, 1, LIBFIVE_EVAL_ARRAY_SIZE>, 1, Eigen::Dynamic> /* out */) override;
  void evalDerivs(Eigen::Block<Eigen::Array<float, 3, Eigen::Dynamic>, 3, 1, true> out,
                  size_t index = 0) override;
  void evalFeatures(boost::container::small_vector<libfive::Feature, 4>& out) override;

protected:
  std::shared_ptr<const MeshSdf> sdf;
  int hint = -1;  // closest triangle of the previous query (warm start)
};

class OpenSCADOracleClause : public libfive::OracleClause
{
public:
  explicit OpenSCADOracleClause(std::shared_ptr<const MeshSdf> sdf) : sdf(std::move(sdf)) {}

  std::unique_ptr<libfive::Oracle> getOracle() const override
  {
    return std::unique_ptr<libfive::Oracle>(new OpenSCADOracle(sdf));
  }

  // libfive prints oracles by name only, and FrepNode::toString() (the
  // geometry cache key) is built from that print. Include the mesh hash so
  // different meshes give different keys.
  std::string name() const override
  {
    char buf[32];
    std::snprintf(buf, sizeof(buf), "%016llx", (unsigned long long)sdf->hash());
    return std::string("OpenSCADOracleClause_") + buf;
  }

protected:
  std::shared_ptr<const MeshSdf> sdf;  // shared read-only between oracles/threads
};

class FrepNode : public LeafNode
{
public:
  explicit FrepNode(std::shared_ptr<const ModuleInstantiation> mi) : LeafNode(std::move(mi)) {}
  std::string toString() const override;
  std::string name() const override { return "sdf"; }
  std::unique_ptr<const Geometry> createGeometry() const override;
#ifdef ENABLE_PYTHON
  PyObject *expression = nullptr;
#endif
  double x1 = 0, y1 = 0, z1 = 0;
  double x2 = 0, y2 = 0, z2 = 0;
  double res = 0;
};
