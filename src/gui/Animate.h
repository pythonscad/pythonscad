#pragma once

#include <QAction>
#include <QColor>
#include <QIcon>
#include <QList>
#include <QPushButton>
#include <QResizeEvent>
#include <QString>
#include <QTimer>
#include <QWidget>
#include <string>

#include "gui/input/InputDriverEvent.h"
#include "gui/qtgettext.h"
#include "ui_Animate.h"

class MainWindow;

class Animate : public QWidget, public Ui::AnimateWidget
{
  Q_OBJECT

public:
  Animate(QWidget *parent = nullptr);
  Animate(const Animate& source) = delete;
  Animate(Animate&& source) = delete;
  Animate& operator=(const Animate& source) = delete;
  Animate& operator=(Animate&& source) = delete;
  ~Animate() override = default;

  void initGUI();
  bool dumpPictures();
  int nextFrame();

  QTimer *animateTimer;

  void setMainWindow(MainWindow *mainWindow);

  const QList<QAction *>& actions();
  double getAnimTval();

  // True while the widget controls a script which called animate()
  bool hasPythonAnimation() const;

public slots:
  // Called after each run of a design, enters or leaves the mode for animate()
  void updatePythonAnimation();
  void animateUpdate();
  void cameraChanged();
  void editorContentChanged();
  void onActionEvent(InputEventAction *event);
  void pauseAnimation();

  void on_pushButton_MoveToBeginning_clicked();
  void on_pushButton_StepBack_clicked();
  void on_pushButton_StepForward_clicked();
  void on_pushButton_MoveToEnd_clicked();

protected:
  void resizeEvent(QResizeEvent *event) override;

private:
  MainWindow *mainWindow;

  void updatePauseButtonIcon();
  void connectAction(QAction *, QPushButton *);

  void setPythonMode(bool enabled);
  void advancePythonAnimation();
  void requestPythonFrame(size_t frame);
  void showRequestedPythonFrame();
  void showPythonState();

  // The iterator of animate() defines the frames: there is no $t, and the
  // number of frames may be unknown. Steps and time get a different meaning.
  bool pythonMode{false};
  bool pythonPaused{false};
  unsigned pythonGeneration{0};
  double pythonFps{0};
  size_t requestedFrame{0};
  QTimer *requestTimer;
  QString savedTval, savedFps, savedSteps;  // of the fields, to restore them

  double animTVal;
  bool animDumping;
  int animDumpStartStep;
  int animStep;
  int animNumSteps;

  bool fpsOK;
  bool tOK;
  bool steps_ok;

  int initMinWidth;

  QIcon iconRun;
  QIcon iconPause;
  QIcon iconDisabled;
  QList<QAction *> actionList;
  QColor errorBlendColor{"red"};

signals:

private slots:
  void on_e_tval_textChanged(const QString&);
  void on_e_fps_textChanged(const QString&);
  void on_e_fsteps_textChanged(const QString&);
  void on_e_dump_toggled(bool checked);
  void updatedAnimFpsAndAnimSteps();
  void incrementTVal();
  void updateTVal();
  void on_pauseButton_pressed();
};
