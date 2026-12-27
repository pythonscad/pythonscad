/*
 *  OpenSCAD (www.openscad.org)
 *  Copyright (C) 2021      Konstantin Podsvirov <konstantin@podsvirov.pro>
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

#include "export.h"

#include <algorithm>
#include <cmath>
#include <iterator>
#include <memory>
#include <ostream>
#include <set>
#include <string>
#include <vector>

#include "core/ColorUtil.h"
#include "geometry/Polygon2d.h"
#include "src/geometry/PolySet.h"
#include "src/geometry/cgal/cgalutils.h"
#include "src/geometry/PolySetUtils.h"
#include <unordered_map>
#include "src/utils/boost-utils.h"
#include <src/utils/hash.h>
#ifdef ENABLE_CAIRO
#include <cairo.h>
#include <cairo-pdf.h>
#endif

#include "export_foldable.h"
#include "utils/printutils.h"

void output_ps(std::ostream& output, std::vector<sheetS>& sheets, const plotSettingsS& plot_s)
{
  double factor = 72.0 / 25.4;
  output << "%!PS-Adobe-2.0\n";
  output << "%%Orientation: Portrait\n";
  output << "%%DocumentMedia: " << plot_s.paperformat << " " << plot_s.paperwidth * factor << " "
         << plot_s.paperheight * factor << "\n";
  output << "/Times-Roman findfont " << plot_s.lasche * 2 << " scalefont setfont 0.1 setlinewidth\n";

  int pages = 0;
  for (auto& sheet : sheets) {
    // doppelte in lines loesche//n
    output << "%%Page: " << pages + 1 << "\n";

    //    printf("line size is %d\n",sheet.lines.size());
    output << "0 0 0 setrgbcolor\n";
    double xofs = (plot_s.paperwidth - sheet.max[0] + sheet.min[0]) / 2.0 - sheet.min[0];
    double yofs = (plot_s.paperheight - sheet.max[1] + sheet.min[1]) / 2.0 - sheet.min[1];

    for (unsigned int i = 0; i < sheet.lines.size(); i++) {
      if (sheet.lines[i].dashed) output << "[2.5 2] 0 setdash\n";
      else output << "[3 0 ] 0 setdash\n";
      output << "newpath\n";
      output << (xofs + sheet.lines[i].p1[0]) * factor << " " << (yofs + sheet.lines[i].p1[1]) * factor
             << " moveto\n";
      output << (xofs + sheet.lines[i].p2[0]) * factor << " " << (yofs + sheet.lines[i].p2[1]) * factor
             << " lineto\n";
      output << "stroke\n";
    }
    for (unsigned int i = 0; i < sheet.label.size(); i++) {
      output << (xofs + sheet.label[i].pt[0]) * factor << " " << (yofs + sheet.label[i].pt[1]) * factor
             << " moveto\n";
      output << "gsave " << sheet.label[i].rot << " rotate ( " << sheet.label[i].text
             << " ) show grestore \n";
    }
    output << "10 10 moveto\n";
    std::string filename = "a.ps";  // TODO weg
    output << "( " << filename << "/" << pages + 1 << ") show \n";
    output << "showpage\n";
    pages++;
  }
  return;
}

namespace {

struct PaperSize {
  const char *name;
  double width, height;  // portrait, in mm
};

// Smallest first: a drawing goes on the first one it fits on.
constexpr PaperSize paperSizes[] = {
  {"A4", 210, 297}, {"A3", 297, 420}, {"A2", 420, 594}, {"A1", 594, 841}, {"A0", 841, 1189},
};

// Paper and placement of one drawing.
struct PsPage {
  std::string media;
  int width, height;  // in points
  double x, y;        // translation which centers the drawing on the paper, in mm
};

int mm_to_points(double mm)
{
  return static_cast<int>(std::lround(mm * 72.0 / 25.4));
}

PsPage layout_page(const Geometry& geom)
{
  constexpr double tolerance = 0.01;

  const BoundingBox bbox = geom.getBoundingBox();
  const double width = bbox.max().x() - bbox.min().x();
  const double height = bbox.max().y() - bbox.min().y();
  const bool landscape = width > height;

  const auto shorter = std::min(width, height) - tolerance;
  const auto longer = std::max(width, height) - tolerance;
  // Larger than any paper: a page of the size of the drawing, so that nothing is cut off.
  std::string media = "Custom";
  double paperWidth = width;
  double paperHeight = height;
  const auto *paper =
    std::find_if(std::begin(paperSizes), std::end(paperSizes),
                 [&](const PaperSize& size) { return shorter <= size.width && longer <= size.height; });
  if (paper != std::end(paperSizes)) {
    media = paper->name;
    paperWidth = landscape ? paper->height : paper->width;
    paperHeight = landscape ? paper->width : paper->height;
  } else {
    LOG(message_group::Export_Warning,
        "The drawing is larger than A0, its PostScript page has the size of the drawing.");
  }
  const Vector3d center = bbox.center();
  return {media, mm_to_points(paperWidth), mm_to_points(paperHeight), paperWidth / 2 - center.x(),
          paperHeight / 2 - center.y()};
}

void set_color(std::ostream& output, const Color4f& color)
{
  output << color.r() << " " << color.g() << " " << color.b() << " setrgbcolor\n";
}

void append_path(std::ostream& output, const Outline2d& outline, bool closed)
{
  for (size_t i = 0; i < outline.vertices.size(); ++i) {
    const auto& p = outline.vertices[i];
    output << p.x() << " " << p.y() << (i == 0 ? " moveto\n" : " lineto\n");
  }
  if (closed) output << "closepath\n";
}

// Same rules as for SVG: the color of an object wins over the fill color of the options.
void append_outlines(std::ostream& output, std::vector<Outline2d> outlines,
                     const ExportSvgOptions& options, bool closed)
{
  const Color4f black(0.0f, 0.0f, 0.0f);

  // One path per color, as holes are outlines of their own.
  while (!outlines.empty()) {
    const Color4f color = outlines[0].color;
    const auto rest =
      std::stable_partition(outlines.begin(), outlines.end(),
                            [&](const Outline2d& outline) { return outline.color == color; });

    output << "newpath\n";
    for (auto it = outlines.begin(); it != rest; ++it) {
      if (!it->vertices.empty()) append_path(output, *it, closed);
    }
    outlines.erase(outlines.begin(), rest);

    const bool hasColor = color.r() >= 0;
    if (closed && (hasColor ? color.a() != 0 : options.fill)) {
      output << "gsave\n";
      set_color(output, hasColor ? color : OpenSCAD::getColor(options.fillColor, black));
      output << "fill\ngrestore\n";
    }
    if (!closed || options.stroke) {
      set_color(output, !closed && hasColor ? color : OpenSCAD::getColor(options.strokeColor, black));
      output << "stroke\n";
    }
  }
}

void append_drawing(std::ostream& output, const std::shared_ptr<const Geometry>& geom,
                    const ExportSvgOptions& options)
{
  if (const auto list = std::dynamic_pointer_cast<const GeometryList>(geom)) {
    for (const auto& item : list->getChildren()) append_drawing(output, item.second, options);
  } else if (const auto poly = std::dynamic_pointer_cast<const Polygon2d>(geom)) {
    append_outlines(output, poly->outlines(), options, true);
    append_outlines(output, poly->polylines(), options, false);
  }
}

// Text for a DSC comment, which ends at the line break.
std::string dsc_text(std::string text)
{
  std::replace_if(text.begin(), text.end(), [](unsigned char c) { return c < 32; }, ' ');
  return text;
}

/*
 * 2D: every drawing on a page of its own, centered and in true size (1 unit = 1 mm).
 */
void export_drawings(const ExportPages& pages, std::ostream& output, const ExportInfo& exportInfo)
{
  const ExportSvgOptions defaultOptions;
  const ExportSvgOptions& options = exportInfo.optionsSvg ? *exportInfo.optionsSvg : defaultOptions;

  std::vector<PsPage> layouts;
  std::set<std::string> media;
  int maxWidth = 0;
  int maxHeight = 0;
  for (const auto& page : pages) {
    layouts.push_back(layout_page(*page));
    maxWidth = std::max(maxWidth, layouts.back().width);
    maxHeight = std::max(maxHeight, layouts.back().height);
  }

  output << "%!PS-Adobe-3.0\n"
         << "%%Creator: " << EXPORT_CREATOR << "\n"
         << "%%Title: " << dsc_text(exportInfo.title) << "\n"
         << "%%LanguageLevel: 2\n"
         << "%%Pages: " << pages.size() << "\n"
         << "%%BoundingBox: 0 0 " << maxWidth << " " << maxHeight << "\n";
  for (const auto& page : layouts) {
    if (!media.insert(page.media).second) continue;
    output << (media.size() == 1 ? "%%DocumentMedia: " : "%%+ ") << page.media << " "
           << std::min(page.width, page.height) << " " << std::max(page.width, page.height)
           << " 0 () ()\n";
  }
  // Select the paper only when it changes, as setpagedevice starts a new sheet in duplex mode.
  output << "%%EndComments\n"
         << "%%BeginProlog\n"
         << "/pagesize {\n"
         << "  /ph exch def /pw exch def\n"
         << "  currentpagedevice /PageSize get aload pop ph ne exch pw ne or\n"
         << "  { << /PageSize [pw ph] >> setpagedevice } if\n"
         << "} def\n"
         << "%%EndProlog\n";

  for (size_t i = 0; i < pages.size(); ++i) {
    const auto& page = layouts[i];
    output << "%%Page: " << i + 1 << " " << i + 1 << "\n"
           << "%%PageMedia: " << page.media << "\n"
           << "%%PageBoundingBox: 0 0 " << page.width << " " << page.height << "\n"
           << "%%BeginPageSetup\n"
           << page.width << " " << page.height << " pagesize\n"
           << "%%EndPageSetup\n"
           << "gsave\n"
           << "72 25.4 div dup scale\n"
           << page.x << " " << page.y << " translate\n"
           << options.strokeWidth << " setlinewidth 4 setmiterlimit\n";
    append_drawing(output, pages[i], options);
    output << "grestore\n"
           << "showpage\n";
  }
  output << "%%EOF\n";
}

/*
 * 3D: sheets to cut out and fold. Every object gets its own sheets.
 */
void export_foldable(const ExportPages& objects, std::ostream& output)
{
  plotSettingsS plot_s;
  plot_s.lasche = 10.0;
  plot_s.rand = 5.0;
  plot_s.paperformat = "A4";
  plot_s.bestend = 0;  // TODO besser
  if (strcmp(plot_s.paperformat, "A4") == 0) {
    plot_s.paperheight = 298;
    plot_s.paperwidth = 210;
  } else {
    plot_s.paperheight = 420;
    plot_s.paperwidth = 298;
  }

  std::vector<sheetS> sheets;
  for (const auto& object : objects) {
    std::shared_ptr<const PolySet> ps = PolySetUtils::getGeometryAsPolySet(object);
    if (ps == nullptr) {
      LOG(message_group::Export_Error, "Only 3D solids can be unfolded.");
      return;
    }
    const auto folded = fold_3d(ps, plot_s);
    sheets.insert(sheets.end(), folded.begin(), folded.end());
  }
  output_ps(output, sheets, plot_s);
}

}  // namespace

void export_ps(const std::shared_ptr<const Geometry>& geom, std::ostream& output,
               const ExportInfo& exportInfo)
{
  export_ps(ExportPages{geom}, output, exportInfo);
}

void export_ps(const ExportPages& pages, std::ostream& output, const ExportInfo& exportInfo)
{
  if (pages.empty()) return;
  if (pages[0]->getDimension() == 2) export_drawings(pages, output, exportInfo);
  else export_foldable(pages, output);
}
