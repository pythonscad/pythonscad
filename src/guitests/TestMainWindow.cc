#include "TestMainWindow.h"

#include <QAction>
#include <QApplication>
#include <QClipboard>
#include <QFileDialog>
#include <QFileInfo>
#include <QLineEdit>
#include <QMenu>
#include <QMessageBox>
#include <QPushButton>
#include <QString>
#include <QStringList>
#include <QTemporaryDir>
#include <QTest>
#include <QTimer>
#include <QUrl>
#include <Qsci/qsciscintilla.h>

#include "gui/ColorLabel.h"
#include "gui/ColorList.h"
#include "gui/ImportUtils.h"
#include "gui/ScintillaEditor.h"
#include "genlang/language.h"
#include "platform/PlatformUtils.h"
#include "utils/printutils.h"

void TestMainWindow::checkOpenTabPropagateToWindow()
{
  restoreWindowInitialState();

  QString filename = fixturePath("basic-ux/empty.scad");

  // When we open a new file,
  window->tabManager->open(filename);

  // The window title must also have the name of open file
  QCOMPARE(window->windowTitle(), QFileInfo(filename).absoluteFilePath());

  filename = fixturePath("basic-ux/empty2.scad");

  // When we open a new file,
  window->tabManager->open(filename);

  // The window title must also have the name of open file
  QCOMPARE(window->windowTitle(), QFileInfo(filename).absoluteFilePath());
}

void TestMainWindow::checkSaveToShouldUpdateWindowTitle()
{
  restoreWindowInitialState();

  QString filename = fixturePath("basic-ux/empty.scad");

  // When we open a new file,
  window->tabManager->open(filename);

  window->tabManager->saveAs(window->activeEditor, "test-tmp.scad");

  // The window title must also have the name of open file
  QCOMPARE(window->windowTitle(), "test-tmp.scad");
}

void TestMainWindow::checkFileDropLogsToConsole()
{
  restoreWindowInitialState();

  const QString filename = fixturePath("basic-ux/empty.scad");
  window->console->clear();

  // Dropping a file onto the editor emits uriDropped
  emit static_cast<ScintillaEditor *>(window->activeEditor)->uriDropped(QUrl::fromLocalFile(filename));
  QCOMPARE(window->activeEditor->filepath, filename);

  window->console->update();
  QVERIFY(window->console->toPlainText().contains("Loaded design '" + filename + "'."));

  window->tabManager->closeCurrentTab();
}

void TestMainWindow::checkRequestOpenFileLogsToConsole()
{
  restoreWindowInitialState();

  // Open an empty tab so window->isEmpty() is true for requestOpenFile()
  window->tabManager->actionNew();
  QVERIFY(window->isEmpty());

  const QString filename = fixturePath("basic-ux/empty.scad");
  window->console->clear();

  scadApp->requestOpenFile(filename);
  QCOMPARE(window->activeEditor->filepath, filename);

  window->console->update();
  QVERIFY(window->console->toPlainText().contains("Loaded design '" + filename + "'."));

  window->tabManager->closeCurrentTab();
  window->tabManager->closeCurrentTab();
}

void TestMainWindow::checkTabManagerLogsToConsole()
{
  restoreWindowInitialState();

  const QString filename = fixturePath("basic-ux/empty.scad");
  window->console->clear();

  // TabManager::open() without an outer scopedSetCurrentOutput()
  window->tabManager->open(filename);
  window->console->update();
  QVERIFY(window->console->toPlainText().contains("Loaded design '" + filename + "'."));

  // TabManager::refreshDocument() without an outer guard
  window->console->clear();
  QVERIFY(window->tabManager->refreshDocument());
  window->console->update();
  QVERIFY(window->console->toPlainText().contains("Loaded design '" + filename + "'."));

  // TabManager::canCloseTabs() via closeCurrentTab() while locked, without an outer guard
  window->console->clear();
  {
    const GuiLocker lock;
    window->tabManager->closeCurrentTab();
  }
  window->console->update();
  QVERIFY(window->console->toPlainText().contains("Can't close a tab during a preview or render."));

  // TabManager::saveAs(editor, filepath) without an outer guard
  QTemporaryDir dir;
  QVERIFY(dir.isValid());
  const QString savePath = dir.filePath("saved.scad");
  window->console->clear();
  QVERIFY(window->tabManager->saveAs(window->activeEditor, savePath));
  window->console->update();
  QVERIFY(window->console->toPlainText().contains("Saved design '" + savePath + "'."));

  window->tabManager->closeCurrentTab();
}

void TestMainWindow::checkNestedScopedOutputRestoresHandler()
{
  restoreWindowInitialState();

  struct Capture {
    int outputCalls = 0;
    int diagnosticCalls = 0;
  } capture;

  const auto onOutput = [](const Message&, void *data) { static_cast<Capture *>(data)->outputCalls++; };
  const auto onDiagnostic = [](const Message&, void *data) {
    static_cast<Capture *>(data)->diagnosticCalls++;
  };

  const ScopedOutputHandler customGuard(
    {.output = onOutput, .diagnostic = onDiagnostic, .userdata = &capture});

  const QString filename = fixturePath("basic-ux/empty.scad");
  window->console->clear();

  {
    auto outerGuard = window->scopedSetCurrentOutput();
    window->tabManager->open(filename);
    {
      const GuiLocker lock;
      window->tabManager->closeCurrentTab();
    }
    LOG("Outer output handler still active.");
  }

  // After outerGuard exits, the previous custom output/diagnostic handlers must be restored.
  LOG(message_group::UI_Warning, "Restored custom handler check.");

  window->console->update();
  const auto text = window->console->toPlainText();
  QVERIFY(text.contains("Loaded design '" + filename + "'."));
  QVERIFY(text.contains("Can't close a tab during a preview or render."));
  QVERIFY(text.contains("Outer output handler still active."));
  QVERIFY(!text.contains("Restored custom handler check."));
  QCOMPARE(capture.outputCalls, 1);
  QCOMPARE(capture.diagnosticCalls, 1);

  window->tabManager->closeCurrentTab();
}

void TestMainWindow::copyColorName_data()
{
  QTest::addColumn<QString>("caption");
  QTest::addColumn<QString>("name");
  QTest::newRow("XKCD") << QString("adobe") << QString("xkcd:adobe");
  QTest::newRow("web") << QString("aliceblue") << QString("aliceblue");
}

void TestMainWindow::copyColorName()
{
  QFETCH(QString, caption);
  QFETCH(QString, name);

  auto *list = window->colorListWidget;
  auto *swatch = list->findChild<ColorLabel *>(caption);
  auto *selectedName = list->findChild<QLineEdit *>("lineEditColorNameSelected");
  auto *copy = list->findChild<QAction *>("actionCopyColorName");
  QVERIFY(swatch && selectedName && copy);

  QTest::mouseClick(swatch, Qt::LeftButton);
  QCOMPARE(swatch->text(), caption);
  QCOMPARE(selectedName->text(), name);
  copy->trigger();
  QCOMPARE(QApplication::clipboard()->text(), name);
}

void TestMainWindow::importMenuListsAllFormats()
{
  auto *menu = window->findChild<QMenu *>("menuImport");
  QVERIFY(menu);
  QStringList texts;
  for (auto *action : menu->actions()) texts << action->text();
  for (const auto& format : Importer::formats()) {
    QCOMPARE(texts.contains(format.label()), format.available);
  }
  // Every format must produce code in both languages.
  for (const auto& format : Importer::formats()) {
    for (const auto& ext : format.extensions) {
      QVERIFY(!Importer::importStatement("a." + ext, LANG_PYTHON, true).isEmpty());
      QVERIFY(!Importer::importStatement("a." + ext, LANG_SCAD, false).isEmpty());
    }
  }
}

void TestMainWindow::importMenuInsertsStatement()
{
  restoreWindowInitialState();
  window->tabManager->open(fixturePath("basic-ux/cube.scad"));
  QTRY_VERIFY_WITH_TIMEOUT(!GuiLocker::isLocked(), 30000);
  const QString before = window->activeEditor->toPlainText();
  const QString file = fixturePath("json/data.json");
  window->activeEditor->setCursorPosition(0, 0);

  const bool hadNoNativeDialogs = QApplication::testAttribute(Qt::AA_DontUseNativeDialogs);
  QApplication::setAttribute(Qt::AA_DontUseNativeDialogs);
  QString filter;
  QTimer responder;
  connect(&responder, &QTimer::timeout, this, [&]() {
    if (auto *dialog = qobject_cast<QFileDialog *>(QApplication::activeModalWidget())) {
      filter = dialog->selectedNameFilter();
      dialog->findChild<QLineEdit *>("fileNameEdit")->setText(file);
      QMetaObject::invokeMethod(dialog, "accept");
    }
  });
  responder.start(50);
  for (auto *action : window->findChild<QMenu *>("menuImport")->actions()) {
    if (action->text().startsWith("JSON")) action->trigger();
  }
  responder.stop();
  QApplication::setAttribute(Qt::AA_DontUseNativeDialogs, hadNoNativeDialogs);

  QCOMPARE(filter, QString("JSON data (*.json)"));
  const QString expected = "data = import(\"" + QFileInfo(file).absoluteFilePath() + "\");\n" + before;
  QCOMPARE(window->activeEditor->toPlainText(), expected);
  window->activeEditor->setContentModified(false);
}

void TestMainWindow::importStatementPosition()
{
  restoreWindowInitialState();
  window->tabManager->open(fixturePath("basic-ux/empty.scad"));
  QTRY_VERIFY_WITH_TIMEOUT(!GuiLocker::isLocked(), 30000);
  auto *editor = window->activeEditor;
  editor->language = LANG_PYTHON;
  const QString stl = "model = osimport(\"/a.stl\")\nmodel.show()\n";
  const QString png = "model = surface(\"/b.png\")\nmodel.show()\n";

  // Below the module import, even with the cursor above it; several files keep their order.
  editor->setPlainText("from pythonscad import *\nx = 1\n");
  editor->setCursorPosition(0, 0);
  window->insertImport("/a.stl");
  window->insertImport("/b.png");
  QCOMPARE(editor->toPlainText(), "from pythonscad import *\n" + stl + png + "x = 1\n");

  // Module import without a line break after it.
  editor->setPlainText("from pythonscad import *");
  window->insertImport("/a.stl");
  QCOMPARE(editor->toPlainText(), "from pythonscad import *\n" + stl);

  // Without the module import it is added.
  editor->setPlainText("");
  window->insertImport("/a.stl");
  QCOMPARE(editor->toPlainText(), "from pythonscad import *\n" + stl);

  editor->setPlainText("");
  editor->setContentModified(false);
  editor->language = LANG_SCAD;
}

void TestMainWindow::exportFormatMenuListsAllFormats()
{
  auto *menu = window->findChild<QMenu *>("menuExportFormat");
  QVERIFY(menu);
  // Every format action defined in MainWindow.ui must be reachable from the menu.
  int count = 0;
  for (auto *action : window->findChildren<QAction *>()) {
    const QString name = action->objectName();
    if (!name.startsWith("fileActionExport") || name == "fileActionExport" ||
        name == "fileActionExportAs") {
      continue;
    }
    ++count;
    QVERIFY2(menu->actions().contains(action), qPrintable(name));
  }
  QVERIFY(count > 0);
}

void TestMainWindow::exportFormatMenuPreselectsFormat_data()
{
  QTest::addColumn<QString>("actionName");
  QTest::addColumn<QString>("filterStart");
  QTest::addColumn<QString>("suffix");
  QTest::addColumn<bool>("needsRender");
  // PNG and CSG must not ask for a render; the others resume with the format after it.
  QTest::newRow("PNG") << "fileActionExportImage" << "PNG" << "png" << false;
  QTest::newRow("CSG") << "fileActionExportCSG" << "CSG" << "csg" << false;
  QTest::newRow("binary STL") << "fileActionExportBinarySTL" << "Binary STL" << "stl" << true;
  QTest::newRow("PostScript") << "fileActionExportPS" << "PostScript" << "ps" << true;
  QTest::newRow("STEP") << "fileActionExportSTP" << "STEP" << "stp" << true;
}

void TestMainWindow::exportFormatMenuPreselectsFormat()
{
  QFETCH(QString, actionName);
  QFETCH(QString, filterStart);
  QFETCH(QString, suffix);
  QFETCH(bool, needsRender);

  restoreWindowInitialState();
  window->tabManager->open(fixturePath("basic-ux/cube.scad"));
  QTRY_VERIFY_WITH_TIMEOUT(!GuiLocker::isLocked(), 30000);
  window->rootGeom.reset();

  const bool hadNoNativeDialogs = QApplication::testAttribute(Qt::AA_DontUseNativeDialogs);
  QApplication::setAttribute(Qt::AA_DontUseNativeDialogs);

  // Answer the modal dialogs: accept the render prompt, record and cancel the save-as dialog.
  int renderPrompts = 0;
  QString filter;
  QString file;
  QTimer responder;
  connect(&responder, &QTimer::timeout, this, [&]() {
    auto *modal = QApplication::activeModalWidget();
    if (auto *box = qobject_cast<QMessageBox *>(modal)) {
      ++renderPrompts;
      box->defaultButton()->click();
    } else if (auto *dialog = qobject_cast<QFileDialog *>(modal)) {
      filter = dialog->selectedNameFilter();
      file = dialog->selectedFiles().value(0);
      dialog->reject();
    }
  });
  responder.start(50);

  auto *action = window->findChild<QAction *>(actionName);
  QVERIFY(action);
  action->trigger();
  QTRY_VERIFY_WITH_TIMEOUT(!filter.isEmpty(), 30000);
  responder.stop();
  QApplication::setAttribute(Qt::AA_DontUseNativeDialogs, hadNoNativeDialogs);

  QCOMPARE(renderPrompts, needsRender ? 1 : 0);
  QVERIFY2(filter.startsWith(filterStart), qPrintable(filter));
  QCOMPARE(QFileInfo(file).fileName(), "cube." + suffix);
}

void TestMainWindow::exportPostScriptAcceptsAnyDimension()
{
  // 2D gives printable pages, 3D foldable sheets; all other geometry formats are limited to one.
  QCOMPARE(fileformat::requiredDimension(FileFormat::PS), 0u);
  QCOMPARE(fileformat::requiredDimension(FileFormat::SVG), 2u);
  QCOMPARE(fileformat::requiredDimension(FileFormat::ASCII_STL), 3u);
}
