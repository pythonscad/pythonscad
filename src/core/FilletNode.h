#pragma once

#include "node.h"
#include "Value.h"
#include <src/geometry/linalg.h>
#include "src/geometry/PolySet.h"

// How the mask (second child) selects the edges to fillet.
enum class FilletSelMode {
  Edges,    // an edge is selected when the mask covers its midpoint
  Corners,  // an edge is selected when the mask covers both of its corners
};

class FilletNode : public LeafNode
{
public:
  FilletNode(std::shared_ptr<const ModuleInstantiation> mi) : LeafNode(std::move(mi)) {}
  std::string toString() const override
  {
    std::ostringstream stream;
    stream << "fillet( r = " << r << " fn = " << fn << " minang = " << minang
           << " selmode = " << (selmode == FilletSelMode::Corners ? "corners" : "edges") << " )";
    return stream.str();
  }
  std::string name() const override { return "fillet"; }
  std::unique_ptr<const Geometry> createGeometry() const override;
  double r;
  double minang;
  int fn = 2;
  FilletSelMode selmode = FilletSelMode::Edges;
};
