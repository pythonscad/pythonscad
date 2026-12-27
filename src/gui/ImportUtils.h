#pragma once

#include <QList>
#include <QString>
#include <QStringList>

/// A file format that can be brought into a design with a statement in the editor.
struct ImportFormat {
  enum class Kind { Model3D, Shape2D, HeightMap, Data };

  Kind kind;
  QString name;
  QStringList extensions;  // lower case, without dot
  bool available;          // false when this build lacks the library to read it

  /** Name with its extensions, e.g. "STEP (*.step *.stp)". Also valid as Qt name filter. */
  QString label() const;
};

/**
 * The formats known to the GUI. Import menu, file dialogs, drag & drop and opening a file
 * all use this list, so a new format only has to be added here.
 */
class Importer
{
public:
  static const QList<ImportFormat>& formats();
  /** Extensions of all formats which are available in this build. */
  static QStringList availableExtensions();
  /** Qt name filter which matches all available formats. */
  static QString allFormatsFilter();

  /** True for designs (scad, csg, py), which are loaded into the editor as they are. */
  static bool isDesignSuffix(const QString& suffix);
  /** True for files which need an import statement. */
  static bool isImportSuffix(const QString& suffix);

  /** Suffix for opening a path in the editor when QFileInfo::suffix() is empty (e.g. no dot). */
  static QString effectiveSuffixForOpen(const QString& path);

  /**
   * Code which imports the file, or an empty string if it is not an import format.
   * @param language LANG_PYTHON or LANG_SCAD
   * @param withHeader also import the pythonscad module (Python only)
   */
  static QString importStatement(const QString& path, int language, bool withHeader);
};
