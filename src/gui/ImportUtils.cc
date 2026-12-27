#include "gui/ImportUtils.h"

#include <QFileInfo>
#include <QList>
#include <QString>
#include <QStringList>

#include "genlang/language.h"

namespace {

#ifdef ENABLE_LIB3MF
constexpr bool has3mf = true;
#else
constexpr bool has3mf = false;
#endif
#ifdef ENABLE_CGAL
constexpr bool hasNef3 = true;
#else
constexpr bool hasNef3 = false;
#endif
#ifdef ENABLE_CDR
constexpr bool hasCdr = true;
#else
constexpr bool hasCdr = false;
#endif

QString patterns(const QStringList& extensions)
{
  return QStringLiteral("*.") + extensions.join(QStringLiteral(" *."));
}

const ImportFormat *findFormat(const QString& suffix)
{
  for (const auto& format : Importer::formats()) {
    if (format.extensions.contains(suffix)) return &format;
  }
  return nullptr;
}

}  // namespace

QString ImportFormat::label() const
{
  return QStringLiteral("%1 (%2)").arg(name, patterns(extensions));
}

const QList<ImportFormat>& Importer::formats()
{
  using Kind = ImportFormat::Kind;
  static const QList<ImportFormat> list = {
    {Kind::Model3D, "3MF", {"3mf"}, has3mf},
    {Kind::Model3D, "STL", {"stl"}, true},
    {Kind::Model3D, "STEP", {"step", "stp"}, true},
    {Kind::Model3D, "OBJ", {"obj"}, true},
    {Kind::Model3D, "OFF", {"off"}, true},
    {Kind::Model3D, "NEF3", {"nef3"}, hasNef3},
    {Kind::Shape2D, "SVG", {"svg"}, true},
    {Kind::Shape2D, "DXF", {"dxf"}, true},
    {Kind::Shape2D, "CorelDRAW", {"cdr"}, hasCdr},
    {Kind::HeightMap, "PNG height map", {"png"}, true},
    {Kind::HeightMap, "Text height map", {"dat"}, true},
    {Kind::Data, "JSON data", {"json"}, true},
  };
  return list;
}

QStringList Importer::availableExtensions()
{
  QStringList extensions;
  for (const auto& format : formats()) {
    if (format.available) extensions << format.extensions;
  }
  return extensions;
}

QString Importer::allFormatsFilter()
{
  return QStringLiteral("Importable files (%1)").arg(patterns(availableExtensions()));
}

bool Importer::isDesignSuffix(const QString& suffix)
{
#ifdef ENABLE_PYTHON
  if (suffix == QLatin1String("py")) return true;
#endif
  return suffix == QLatin1String("scad") || suffix == QLatin1String("csg");
}

bool Importer::isImportSuffix(const QString& suffix)
{
  return findFormat(suffix) != nullptr;
}

QString Importer::effectiveSuffixForOpen(const QString& path)
{
  const QFileInfo fileinfo(path);
  const QString suffix = fileinfo.suffix().toLower();
  if (isDesignSuffix(suffix) || isImportSuffix(suffix)) {
    return suffix;
  }
  QStringList known = {"scad", "csg"};
#ifdef ENABLE_PYTHON
  known << "py";
#endif
  for (const auto& format : formats()) known << format.extensions;

  const QString absLower = fileinfo.absoluteFilePath().toLower();
  QString bestExt;
  for (const auto& ext : known) {
    if (absLower.endsWith(QLatin1Char('.') + ext) && ext.size() > bestExt.size()) {
      bestExt = ext;
    }
  }
  return bestExt;
}

QString Importer::importStatement(const QString& path, int language, bool withHeader)
{
  const auto *format = findFormat(effectiveSuffixForOpen(path));
  if (!format) return {};

  QString escaped = path;
  escaped.replace(QLatin1Char('\\'), QLatin1String("\\\\"));
  escaped.replace(QLatin1Char('"'), QLatin1String("\\\""));
  const QString file = QLatin1Char('"') + escaped + QLatin1Char('"');
  const bool isSurface = format->kind == ImportFormat::Kind::HeightMap;

  if (language != LANG_PYTHON) {
    if (format->kind == ImportFormat::Kind::Data) return "data = import(" + file + ");\n";
    return (isSurface ? "surface(" : "import(") + file + ");\n";
  }

  const QString header = withHeader ? "from pythonscad import *\n" : "";
  if (format->kind == ImportFormat::Kind::Data) {
    return header + "import json\ndata = json.load(open(" + file + ", encoding=\"utf-8\"))\n";
  }
  return header + "model = " + (isSurface ? "surface(" : "osimport(") + file + ")\nmodel.show()\n";
}
