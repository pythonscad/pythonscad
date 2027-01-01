#include "gui/Animate.h"

#include <QAction>
#include <QBoxLayout>
#include <QFormLayout>
#include <QIcon>
#include <QList>
#include <QPalette>
#include <QPushButton>
#include <QResizeEvent>
#include <QSignalBlocker>
#include <QSlider>
#include <QTimer>
#include <QWidget>
#include <algorithm>
#include <filesystem>
#include <iostream>
#include <string>

#include "gui/MainWindow.h"
#include "gui/UIUtils.h"
#include "openscad_gui.h"
#ifdef ENABLE_PYTHON
#include "python/py_animate.h"
#endif
#include "utils/printutils.h"

Animate::Animate(QWidget *parent) : QWidget(parent)
{
  setupUi(this);
  initGUI();

  const auto width = animateParameters->minimumSizeHint().width();
  const auto margins = layout()->contentsMargins();
  const auto scrollMargins = scrollAreaWidgetContents->layout()->contentsMargins();
  const auto parameterMargins = animateParameters->layout()->contentsMargins();
  initMinWidth = width + margins.left() + margins.right() + scrollMargins.left() +
                 scrollMargins.right() + parameterMargins.left() + parameterMargins.right();
}

void Animate::initGUI()
{
  this->animStep = 0;
  this->animNumSteps = 0;
  this->animTVal = 0.0;
  this->animDumping = false;
  this->animDumpStartStep = 0;

  this->iconRun = QIcon::fromTheme("chokusen-animate-play");
  this->iconPause = QIcon::fromTheme("chokusen-animate-pause");
  this->iconDisabled = QIcon::fromTheme("chokusen-animate-disabled");

  animateTimer = new QTimer(this);
  connect(animateTimer, &QTimer::timeout, this, &Animate::incrementTVal);

  requestTimer = new QTimer(this);
  requestTimer->setSingleShot(true);
  requestTimer->setInterval(20);
  connect(requestTimer, &QTimer::timeout, this, &Animate::showRequestedPythonFrame);

  frameSlider->hide();
  connect(frameSlider, &QSlider::valueChanged, this, [this](int value) {
    pauseAnimation();
    requestPythonFrame(value);
  });
}

void Animate::setMainWindow(MainWindow *mainWindow)
{
  this->mainWindow = mainWindow;

  connectAction(this->actionAnimationPauseUnpause, pauseButton);
  connectAction(this->actionAnimationStart, pushButton_MoveToBeginning);
  connectAction(this->actionAnimationStepBack, pushButton_StepBack);
  connectAction(this->actionAnimationStepForward, pushButton_StepForward);
  connectAction(this->actionAnimationEnd, pushButton_MoveToEnd);
  updatePauseButtonIcon();
}

void Animate::connectAction(QAction *action, QPushButton *button)
{
  connect(action, &QAction::triggered, button, &QPushButton::click);
  this->actionList.append(action);
}

void Animate::on_e_tval_textChanged(const QString&)
{
#ifdef ENABLE_PYTHON
  if (pythonMode) {
    bool ok;
    const size_t frame = this->e_tval->text().toUInt(&ok);
    const auto state = python_animation_state();
    // Only what is recorded: a typo must not compute millions of frames
    if (ok && frame >= state.first && frame < state.end) {
      pauseAnimation();
      requestPythonFrame(frame);
    }
    return;
  }
#endif
  double t = this->e_tval->text().toDouble(&this->tOK);
  // Clamp t to 0-1
  if (this->tOK) {
    t = t < 0 ? 0.0 : ((t > 1.0) ? 1.0 : t);
  } else {
    t = 0.0;
  }

  this->animTVal = t;
  emit mainWindow->actionRenderPreview();

  updatePauseButtonIcon();
}

void Animate::on_e_fps_textChanged(const QString&)
{
  updatedAnimFpsAndAnimSteps();
}

void Animate::on_e_fsteps_textChanged(const QString&)
{
  updatedAnimFpsAndAnimSteps();
}

void Animate::updatedAnimFpsAndAnimSteps()
{
  animateTimer->stop();
  if (pythonMode) {
    const double fps = this->e_fps->text().toDouble(&this->fpsOK);
    if (this->fpsOK && fps > 0 && !pythonPaused) {
      animateTimer->setSingleShot(false);
      animateTimer->setInterval(std::max(1, int(1000 / fps)));
      animateTimer->start();
    }
    updatePauseButtonIcon();
    return;
  }

  int numsteps = this->e_fsteps->text().toInt(&this->steps_ok);
  if (this->steps_ok) {
    this->animNumSteps = numsteps;
  } else {
    this->animNumSteps = 0;
  }
  this->animDumping = false;

  double fps = this->e_fps->text().toDouble(&this->fpsOK);
  animateTimer->stop();
  if (this->fpsOK && fps > 0 && this->animNumSteps > 0) {
    this->animStep = int(this->animTVal * this->animNumSteps) % this->animNumSteps;
    animateTimer->setSingleShot(false);
    animateTimer->setInterval(int(1000 / fps));
    animateTimer->start();
  }

  QPalette defaultPalette;
  const auto bgColor = defaultPalette.base().color().toRgb();
  QString redStyleSheet = UIUtils::blendForBackgroundColorStyleSheet(bgColor, errorBlendColor);

  if (this->steps_ok || this->e_fsteps->text() == "") {
    this->e_fsteps->setStyleSheet("");
  } else {
    this->e_fsteps->setStyleSheet(redStyleSheet);
  }

  if (this->fpsOK || this->e_fps->text() == "") {
    this->e_fps->setStyleSheet("");
  } else {
    this->e_fps->setStyleSheet(redStyleSheet);
  }

  updatePauseButtonIcon();
}

void Animate::on_e_dump_toggled(bool checked)
{
  if (!checked) this->animDumping = false;

  updatePauseButtonIcon();
}

// Only called from animate_timer
void Animate::incrementTVal()
{
  if (pythonMode) {
    advancePythonAnimation();
    return;
  }
  if (this->animNumSteps == 0) return;

  if (mainWindow->parameterDock->isVisible()) {
    if (mainWindow->activeEditor->parameterWidget->childHasFocus()) return;
  }

  if (this->animNumSteps > 1) {
    this->animStep = (this->animStep + 1) % this->animNumSteps;
    this->animTVal = 1.0 * this->animStep / this->animNumSteps;
  } else if (this->animNumSteps > 0) {
    this->animStep = 0;
    this->animTVal = 0.0;
  }

  const QString txt = QString::number(this->animTVal, 'f', 5);
  this->e_tval->setText(txt);

  updatePauseButtonIcon();
}

void Animate::updateTVal()
{
  if (this->animNumSteps == 0) return;

  if (this->animStep < 0) {
    this->animStep = this->animNumSteps - this->animStep - 2;
  }

  if (this->animNumSteps > 1) {
    this->animStep = (this->animStep) % this->animNumSteps;
    this->animTVal = 1.0 * this->animStep / this->animNumSteps;
  } else if (this->animNumSteps > 0) {
    this->animStep = 0;
    this->animTVal = 0.0;
  }

  const QString txt = QString::number(this->animTVal, 'f', 5);
  this->e_tval->setText(txt);

  updatePauseButtonIcon();
}

void Animate::pauseAnimation()
{
  if (pythonMode) pythonPaused = true;
  animateTimer->stop();
  updatePauseButtonIcon();
}

void Animate::on_pauseButton_pressed()
{
  if (animateTimer->isActive()) {
    pauseAnimation();
  } else {
    pythonPaused = false;
    this->updatedAnimFpsAndAnimSteps();
  }
}

void Animate::updatePauseButtonIcon()
{
  if (animateTimer->isActive()) {
    pauseButton->setIcon(this->iconPause);
    pauseButton->setToolTip(_("press to pause animation"));
  } else {
    if (this->fpsOK && this->steps_ok) {
      pauseButton->setIcon(this->iconRun);
      pauseButton->setToolTip(_("press to start animation"));
    } else {
      pauseButton->setIcon(this->iconDisabled);
      pauseButton->setToolTip(_("incorrect values"));
    }
  }
}

void Animate::cameraChanged()
{
  this->animateUpdate();  // for now so that we do not change the behavior
}

void Animate::editorContentChanged()
{
  this->animateUpdate();  // for now so that we do not change the behavior
}

void Animate::animateUpdate()
{
  if (pythonMode) return;
  if (mainWindow->animateDockContents->isVisible()) {
    double fps = this->e_fps->text().toDouble(&this->fpsOK);
    if (this->fpsOK && fps <= 0 && !animateTimer->isActive()) {
      animateTimer->stop();
      animateTimer->setSingleShot(true);
      animateTimer->setInterval(50);
      animateTimer->start();
    }
  }
}

bool Animate::dumpPictures()
{
  return this->e_dump->isChecked() && this->animateTimer->isActive();
}

int Animate::nextFrame()
{
#ifdef ENABLE_PYTHON
  if (pythonMode) animStep = static_cast<int>(python_animation_state().current);
#endif
  if (animDumping && animDumpStartStep == animStep) {
    animDumping = false;
    e_dump->setChecked(false);
  } else {
    if (!animDumping) {
      animDumping = true;
      animDumpStartStep = animStep;
    }
  }
  return animStep;
}

void Animate::resizeEvent(QResizeEvent *event)
{
  auto layoutParameters = dynamic_cast<QBoxLayout *>(animateParameters->layout());
  auto layoutButtons = dynamic_cast<QBoxLayout *>(animateButtons->layout());

  if (layoutParameters && layoutButtons) {
    if (layoutParameters->direction() == QBoxLayout::LeftToRight) {
      if (event->size().width() < initMinWidth) {
        layoutParameters->setDirection(QBoxLayout::TopToBottom);
        layoutButtons->setDirection(QBoxLayout::TopToBottom);
        scrollAreaWidgetContents->layout()->invalidate();
      }
    } else {
      if (event->size().width() > initMinWidth) {
        layoutParameters->setDirection(QBoxLayout::LeftToRight);
        layoutButtons->setDirection(QBoxLayout::LeftToRight);
        scrollAreaWidgetContents->layout()->invalidate();
      }
    }
  }

  QWidget::resizeEvent(event);
}

const QList<QAction *>& Animate::actions()
{
  return actionList;
}

void Animate::onActionEvent(InputEventAction *event)
{
  const std::string actionString = event->action;
  const std::string actionName = actionString.substr(actionString.find("::") + 2, std::string::npos);
  for (auto action : actionList) {
    if (actionName == action->objectName().toStdString()) {
      action->trigger();
    }
  }
}

double Animate::getAnimTval()
{
  return animTVal;
}

void Animate::on_pushButton_MoveToBeginning_clicked()
{
  pauseAnimation();
#ifdef ENABLE_PYTHON
  if (pythonMode) {
    requestPythonFrame(python_animation_state().first);
    return;
  }
#endif
  this->animStep = 0;
  this->updateTVal();
}

void Animate::on_pushButton_StepBack_clicked()
{
  pauseAnimation();
#ifdef ENABLE_PYTHON
  if (pythonMode) {
    const auto state = python_animation_state();
    if (state.current > state.first) requestPythonFrame(state.current - 1);
    return;
  }
#endif
  this->animStep -= 1;
  this->updateTVal();
}

void Animate::on_pushButton_StepForward_clicked()
{
  pauseAnimation();
#ifdef ENABLE_PYTHON
  if (pythonMode) {
    requestPythonFrame(python_animation_state().current + 1);
    return;
  }
#endif
  this->animStep += 1;
  this->updateTVal();
}

void Animate::on_pushButton_MoveToEnd_clicked()
{
  pauseAnimation();
#ifdef ENABLE_PYTHON
  if (pythonMode) {
    requestPythonFrame(python_animation_state().end - 1);
    return;
  }
#endif
  this->animStep = this->animNumSteps - 1;
  this->updateTVal();
}

bool Animate::hasPythonAnimation() const
{
#ifdef ENABLE_PYTHON
  // Another window or tab may have run a script since
  const auto state = python_animation_state();
  return pythonMode && state.active && state.generation == pythonGeneration;
#else
  return false;
#endif
}

void Animate::setPythonMode(bool enabled)
{
  if (pythonMode == enabled) return;

  const QSignalBlocker blockTval(e_tval), blockFps(e_fps), blockSteps(e_fsteps);
  animateTimer->stop();
  requestTimer->stop();
  if (enabled) {
    savedTval = e_tval->text();
    savedFps = e_fps->text();
    savedSteps = e_fsteps->text();
    label_time->setText(_("Frame:"));
  } else {
    mainWindow->qglview->setKeyCapture(false);
    e_tval->setText(savedTval);
    e_fps->setText(savedFps);
    e_fsteps->setText(savedSteps);
    this->e_fps->text().toDouble(&this->fpsOK);
    this->e_fsteps->text().toInt(&this->steps_ok);
    label_time->setText(_("Time:"));
  }
  e_fsteps->setReadOnly(enabled);
  frameSlider->setVisible(enabled);
  pythonMode = enabled;
  pythonPaused = false;
  pythonFps = 0;
  animDumping = false;
  updatePauseButtonIcon();
}

void Animate::updatePythonAnimation()
{
#ifdef ENABLE_PYTHON
  const auto state = python_animation_state();
  setPythonMode(state.active);
  if (!state.active) return;

  // The script gets the focus again with its first call of keys()
  if (state.generation != pythonGeneration) mainWindow->qglview->setKeyCapture(false);
  pythonGeneration = state.generation;
  requestTimer->stop();
  // Keep a speed which was chosen in the widget until the script asks for a different one
  if (state.fps != pythonFps) {
    const QSignalBlocker block(e_fps);
    pythonFps = state.fps;
    e_fps->setText(QString::number(state.fps));
  }
  this->steps_ok = true;
  showPythonState();
  // Without the controls there is no way to stop it
  if (mainWindow->animateDock->isHidden()) {
    mainWindow->animateDock->show();
    mainWindow->animateDock->raise();
  }
  updatedAnimFpsAndAnimSteps();
#endif
}

void Animate::showPythonState()
{
#ifdef ENABLE_PYTHON
  const auto state = python_animation_state();
  mainWindow->qglview->setKeyCapture(state.usesKeys);
  const QSignalBlocker blockTval(e_tval), blockSteps(e_fsteps), blockSlider(frameSlider);
  e_tval->setText(QString::number(state.current));
  // An open end is marked with "+", the number is what was computed so far
  const size_t total = state.finished || state.limit == 0 ? state.end : state.limit;
  e_fsteps->setText(QString::number(total) + (state.finished || state.limit > 0 ? "" : "+"));
  frameSlider->setRange(static_cast<int>(state.first), static_cast<int>(state.end) - 1);
  frameSlider->setValue(static_cast<int>(state.current));
#endif
}

void Animate::advancePythonAnimation()
{
#ifdef ENABLE_PYTHON
  if (!hasPythonAnimation()) {
    setPythonMode(false);
    return;
  }
  // No frame is skipped when the computer is too slow, the animation just takes longer
  if (!mainWindow->canShowAnimationFrame()) return;
  if (mainWindow->parameterDock->isVisible() &&
      mainWindow->activeEditor->parameterWidget->childHasFocus()) {
    return;
  }

  const auto before = python_animation_state();
  if (!mainWindow->showAnimationFrame(before.current + 1)) {
    const auto state = python_animation_state();
    if (state.failed && !before.failed) pauseAnimation();
    else if (state.finished) mainWindow->showAnimationFrame(state.first);
  }
  showPythonState();
#endif
}

void Animate::requestPythonFrame(size_t frame)
{
  requestedFrame = frame;
  showRequestedPythonFrame();
}

void Animate::showRequestedPythonFrame()
{
#ifdef ENABLE_PYTHON
  requestTimer->stop();
  if (!hasPythonAnimation()) {
    setPythonMode(false);
    return;
  }
  if (GuiLocker::isLocked()) {
    requestTimer->start();  // the previous frame is not done, only the latest request counts
    return;
  }
  mainWindow->showAnimationFrame(requestedFrame);
  showPythonState();
#endif
}
