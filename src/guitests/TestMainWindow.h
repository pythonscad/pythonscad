#pragma once

#include "UXTest.h"

class TestMainWindow : public UXTest
{
  Q_OBJECT;
private slots:
  void checkOpenTabPropagateToWindow();
  void checkSaveToShouldUpdateWindowTitle();
  void checkFileDropLogsToConsole();
  void checkRequestOpenFileLogsToConsole();
  void checkTabManagerLogsToConsole();
  void checkNestedScopedOutputRestoresHandler();
  void copyColorName_data();
  void copyColorName();
  void importMenuListsAllFormats();
  void importMenuInsertsStatement();
  void importStatementPosition();
  void exportFormatMenuListsAllFormats();
  void exportFormatMenuPreselectsFormat_data();
  void exportFormatMenuPreselectsFormat();
  void exportPostScriptAcceptsAnyDimension();
};
