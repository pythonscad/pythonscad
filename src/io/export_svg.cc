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
#include <cassert>
#include <cmath>
#include <memory>
#include <ostream>
#include <string>
#include <vector>

#include "geometry/Geometry.h"
#include "geometry/PolySet.h"
#include "geometry/Polygon2d.h"
#include "geometry/linalg.h"
#include "io/export.h"

// Escapes a value for use in a double-quoted XML attribute. The colors come
// unchecked from the export options, e.g. -O export-svg/fill-color=...
static std::string xml_attribute(const std::string& value)
{
  std::string result;
  result.reserve(value.size());
  for (const char c : value) {
    switch (c) {
    case '&':  result += "&amp;"; break;
    case '<':  result += "&lt;"; break;
    case '>':  result += "&gt;"; break;
    case '"':  result += "&quot;"; break;
    case '\'': result += "&apos;"; break;
    default:   result += c;
    }
  }
  return result;
}

static void append_svg_sub(std::vector<Outline2d> outlines, std::ostream& output,
                           const ExportInfo& exportInfo, bool closed)
{
  // sort outlines by color
  while (outlines.size() > 0) {
    std::vector<Outline2d> out_remain;
    Color4f col = outlines[0].color;

    const ExportSvgOptions *options;
    const ExportSvgOptions defaultSvgOptions;

    if (exportInfo.optionsSvg) {
      options = exportInfo.optionsSvg.get();
    } else {
      options = &defaultSvgOptions;
    }

    const std::string fill = options->fill ? xml_attribute(options->fillColor) : "none";
    const double strokeWidth = options->strokeWidth;
    output << "<path d=\"\n";
    for (const auto& o : outlines) {
      if (o.vertices.empty()) {
        continue;
      }
      if (o.color != col) {
        out_remain.push_back(o);
        continue;
      }

      const Eigen::Vector2d& p0 = o.vertices[0];
      output << "M " << p0.x() << "," << -p0.y();
      for (unsigned int idx = 1; idx < o.vertices.size(); ++idx) {
        const Eigen::Vector2d& p = o.vertices[idx];
        output << " L " << p.x() << "," << -p.y();
        if ((idx % 6) == 5) {
          output << "\n";
        }
      }
      if (closed) output << " z\n";
      else output << "\n";
    }
    std::string color_str;
    if (col.r() < 0) {
      color_str = fill;
    } else {
      std::stringstream ss;
      if (col.a() == 0) color_str = "none";
      else {
        ss << "#" << std::hex << std::setfill('0') << std::setw(2) << (int)(col.r() * 255)
           << std::setfill('0') << std::setw(2) << (int)(col.g() * 255) << std::setfill('0')
           << std::setw(2) << (int)(col.b() * 255);
        color_str = ss.str();
      }
    }
    output << "\"";
    if (!closed) output << " stroke=\"" << color_str << "\" stroke-width=\"" << strokeWidth << "\"";
    else if (options->stroke)
      output << " stroke=\"" << options->strokeColor << "\" stroke-width=\"" << strokeWidth << "\"";
    output << " fill=\"" << color_str << "\"";
    output << "/>\n";
    outlines = out_remain;
  }
}

static void append_svg(const Polygon2d& poly, std::ostream& output, const ExportInfo& exportInfo)
{
  append_svg_sub(poly.outlines(), output, exportInfo, true);
  append_svg_sub(poly.polylines(), output, exportInfo, false);
}

static void append_svg(const std::shared_ptr<const Geometry>& geom, std::ostream& output,
                       const ExportInfo& exportInfo)
{
  if (const auto geomlist = std::dynamic_pointer_cast<const GeometryList>(geom)) {
    for (const auto& item : geomlist->getChildren()) {
      append_svg(item.second, output, exportInfo);
    }
  } else if (const auto poly = std::dynamic_pointer_cast<const Polygon2d>(geom)) {
    append_svg(*poly, output, exportInfo);
  } else if (std::dynamic_pointer_cast<const PolySet>(geom)) {  // NOLINT(bugprone-branch-clone)
    assert(false && "Unsupported file format");
  } else {  // NOLINT(bugprone-branch-clone)
    assert(false && "Export as SVG for this geometry type is not supported");
  }
}

namespace {

// Bounds of a drawing in SVG coordinates (Y down), rounded outwards to whole units.
struct SvgBounds {
  int minx, miny, width, height;
};

SvgBounds svg_bounds(const Geometry& geom, const ExportInfo& exportInfo)
{
  const BoundingBox bbox = geom.getBoundingBox();
  const ExportSvgOptions defaultSvgOptions;
  const ExportSvgOptions& options = exportInfo.optionsSvg ? *exportInfo.optionsSvg : defaultSvgOptions;

  const double strokePad = options.stroke ? options.strokeWidth / 2.0 : 0.0;
  const int minx = (int)floor(bbox.min().x() - strokePad);
  const int miny = (int)floor(-bbox.max().y() - strokePad);
  const int maxx = (int)ceil(bbox.max().x() + strokePad);
  const int maxy = (int)ceil(-bbox.min().y() + strokePad);
  return {minx, miny, maxx - minx, maxy - miny};
}

void svg_header(std::ostream& output, const SvgBounds& bounds, const std::string& namespaces = "")
{
  output << "<?xml version=\"1.0\" standalone=\"no\"?>\n"
         << "<!DOCTYPE svg PUBLIC \"-//W3C//DTD SVG 1.1//EN\" "
            "\"http://www.w3.org/Graphics/SVG/1.1/DTD/svg11.dtd\">\n"
         << "<svg width=\"" << bounds.width << "mm\" height=\"" << bounds.height << "mm\" viewBox=\""
         << bounds.minx << " " << bounds.miny << " " << bounds.width << " " << bounds.height
         << "\" xmlns=\"http://www.w3.org/2000/svg\"" << namespaces << " version=\"1.1\">\n"
         << "<title>PythonSCAD Model</title>\n";
}

}  // namespace

void export_svg(const std::shared_ptr<const Geometry>& geom, std::ostream& output,
                const ExportInfo& exportInfo)
{
  svg_header(output, svg_bounds(*geom, exportInfo));
  append_svg(geom, output, exportInfo);
  output << "</svg>\n";
}

/*
 * SVG itself has no notion of pages, so this uses the multi-page markup of Inkscape (1.2 and newer):
 * all pages are placed side by side and <inkscape:page> elements tell where each of them is. The
 * viewBox has to be the first page, as Inkscape takes the page at its origin for the whole viewBox.
 * Programs without support for pages therefore show the first one only. Each page is also a layer
 * named page1, page2, ... so that import(..., layer="page2") can read a single one back.
 */
void export_svg(const ExportPages& pages, std::ostream& output, const ExportInfo& exportInfo)
{
  constexpr int pageGap = 10;

  if (pages.empty()) return;
  std::vector<SvgBounds> bounds;
  for (const auto& page : pages) bounds.push_back(svg_bounds(*page, exportInfo));

  svg_header(output, {0, 0, bounds[0].width, bounds[0].height},
             "\n xmlns:inkscape=\"http://www.inkscape.org/namespaces/inkscape\""
             "\n xmlns:sodipodi=\"http://sodipodi.sourceforge.net/DTD/sodipodi-0.dtd\"");

  output << "<sodipodi:namedview id=\"namedview\">\n";
  int x = 0;
  for (size_t i = 0; i < pages.size(); ++i) {
    output << "<inkscape:page id=\"page" << i + 1 << "\" x=\"" << x << "\" y=\"0\" width=\""
           << bounds[i].width << "\" height=\"" << bounds[i].height << "\"/>\n";
    x += bounds[i].width + pageGap;
  }
  output << "</sodipodi:namedview>\n";

  x = 0;
  for (size_t i = 0; i < pages.size(); ++i) {
    output << "<g id=\"layer" << i + 1 << "\" inkscape:groupmode=\"layer\" inkscape:label=\"page"
           << i + 1 << "\" transform=\"translate(" << x - bounds[i].minx << "," << -bounds[i].miny
           << ")\">\n";
    append_svg(pages[i], output, exportInfo);
    output << "</g>\n";
    x += bounds[i].width + pageGap;
  }
  output << "</svg>\n";
}
