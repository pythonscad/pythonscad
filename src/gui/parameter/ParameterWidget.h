/*
 *  OpenSCAD (www.openscad.org)
 *  Copyright (C) 2009-2014 Clifford Wolf <clifford@clifford.at> and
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
#pragma once

#include <QByteArray>
#include <QString>
#include <QTimer>
#include <QWidget>
#include <cstddef>
#include <map>
#include <string>
#include <vector>

#include "core/customizer/ParameterObject.h"
#include "core/customizer/ParameterSet.h"
#include "gui/parameter/ParameterVirtualWidget.h"
#include "gui/qtgettext.h"  // IWYU pragma: keep
#include "ui_ParameterWidget.h"

class ParameterWidget : public QWidget, public Ui::ParameterWidget
{
  Q_OBJECT
private:
  ParameterSets sets;
  std::string source;
  ParameterObjects parameters;
  // Shape of `parameters`: everything that decides which widgets exist and how they are
  // configured. Current values are deliberately excluded - loadSet() restores those.
  std::string parameterShape;
  std::map<ParameterObject *, std::vector<ParameterVirtualWidget *>> widgets;

  QString invalidJsonFile;  // set if a json file was read that could not be parsed
  QTimer autoPreviewTimer;
  bool modified = false;
  bool valuesChanged = false;
  QByteArray pendingSessionState;  // customizer state to apply on next setParameters()
  // UI state captured before a teardown and reapplied by rebuildWidgets().
  std::map<QString, bool> savedGroupStates;
  int savedScrollValue = 0;
  /// mtime+size fingerprint of the companion .json (empty if missing / never primed).
  std::string jsonAutoReloadId;
  /// True while resetForNewDocument() runs processEvents(); blocks re-entrant setParameters().
  bool resettingForNewDocument = false;

public:
  ParameterWidget(QWidget *parent = nullptr);
  /// Clears customizer state so a new disk-backed document can load safely (e.g. reusing an empty tab
  /// after preview). Call before \c readFile when the widget may already have run \c setParameters().
  void resetForNewDocument();
  void readFile(const QString& scadFile);
  void saveFile(const QString& scadFile);
  void saveBackupFile(const QString& scadFile);
  void removeBackupFile(const QString& scadFile);
  void setParameters(const SourceFile *sourceFile, const std::string& source);
  QByteArray getSessionState();
  void setSessionState(const QByteArray& state);
  void applyParameters(SourceFile *sourceFile);
  bool childHasFocus();
  // Values were changed which the design has not been run with yet
  bool hasChangedValues() const { return valuesChanged; }
  bool isModified() const { return modified; }

  /// Companion customizer JSON path for a design file (same basename, .json extension).
  static QString companionJsonPath(const QString& scadFile);
  /// Refresh \c jsonAutoReloadId from the companion file's current mtime+size.
  void primeJsonAutoReloadId(const QString& scadFile);
  void setJsonAutoReloadId(std::string id) { jsonAutoReloadId = std::move(id); }
  const std::string& getJsonAutoReloadId() const { return jsonAutoReloadId; }
  /// Like design-file \c fileChangedOnDisk: updates the fingerprint and returns true on change.
  bool jsonFileChangedOnDisk(const QString& scadFile);
  /// Re-read companion JSON into the preset combo, preserving selection by preset name.
  /// Returns true if the sidecar was reloaded (caller may need to recompile).
  /// On parse failure, keeps prior presets and returns false.
  bool reloadSetsFromDisk(const QString& scadFile);
  /// Select a named preset if present; otherwise fall back to design default.
  void selectPresetByName(const QString& name);
  /// Preset name for the current combo selection (empty for design default).
  QString currentPresetName() const;
  /// Named preset from a session \c customizerState blob (empty for design default / unreadable).
  static QString selectedPresetNameFromSessionState(const QByteArray& customizerState);

public slots:
  void setModified(bool modified = true);
  void setFontFamilySize(const QString& fontfamily, uint fontsize);

protected slots:
  void autoPreview(bool immediate = false);
  void emitParametersChanged();
  void on_comboBoxPreset_activated(int index);
  void onSetNameChanged();
  void on_addButton_clicked();
  void on_deleteButton_clicked();
  void onCollapseAll();
  void onExpandAll();
  void parameterModified(bool immediate);
  void loadSet(size_t index);
  void createSet(const QString& name);
  void updateSetEditability();
  void rebuildWidgets();
  void on_checkBoxAutoPreview_toggled(bool);
  void on_comboBoxDetails_currentIndexChanged(int);

signals:
  // emitted when the effective values of the parameters have changed,
  // and the model view can be updated
  void parametersChanged();
  // emitted when the sets that would be saved to the json file have changed,
  // and the parameter sets should be saved before closing
  void modificationChanged();

protected:
  struct ParameterGroup {
    QString name;
    std::vector<ParameterObject *> parameters;
  };
  std::vector<ParameterGroup> getParameterGroups();
  ParameterVirtualWidget *createParameterWidget(ParameterObject *parameter,
                                                DescriptionStyle descriptionStyle);
  void captureUiState();
  QString getJsonFile(const QString& scadFile);
  void rebuildPresetCombo(const QString& selectedName);
  void cleanSets();
};
