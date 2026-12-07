#pragma once

#include <cstddef>
#include <memory>
#include <vector>

#include "geometry/Geometry.h"
#include "geometry/PolySet.h"
#include "geometry/linalg.h"

// Select: filter the parts of a solid by their position relative to another.
// A (the parts to filter) is separated into its connected pieces.
// Each piece is tested against B (the reference solid):
//   - inside: piece is completely inside B
//   - outside: piece is completely outside B
//   - straddle: piece crosses B's boundary (neither completely inside nor outside)
//
// The result is the union of the pieces that match the relation. The number
// of pieces that do not match is counted as well, for the warning and for
// report=True.
namespace SelectCheck {

enum class Relation {
  Inside,      // piece completely inside B
  NotInside,   // piece NOT completely inside B
  Outside,     // piece completely outside B
  NotOutside,  // piece NOT completely outside B
  Straddle,    // piece crosses B's boundary
  NotStraddle  // piece does NOT cross B's boundary
};

struct Options {
  Relation relation = Relation::Inside;
  unsigned threads = 0;  // 0 = hardware concurrency
};

struct PartInfo {
  int part_index = -1;
  bool matches = false;  // true if part matches the relation criterion
};

struct Result {
  std::vector<PartInfo> parts;                  // individual part results
  std::shared_ptr<const Geometry> selected;  // union of the parts that match, nullptr if none
  size_t count = 0;                          // number of parts that don't match the relation
  bool clean() const { return count == 0; }
};

// Separate A into parts and test each against B for the relation.
// Result::selected holds the parts that match.
Result check(const PolySet& A, const PolySet& B, const Options& opt);

}  // namespace SelectCheck
