#include "MainWindow.h"

#include <QAction>
#include <QApplication>
#include <QCloseEvent>
#include <QDateTime>
#include <QDir>
#include <QDockWidget>
#include <QFileDialog>
#include <QFileInfo>
#include <QInputDialog>
#include <QLabel>
#include <QMenuBar>
#include <QMessageBox>
#include <QPlainTextEdit>
#include <QProgressBar>
#include <QSettings>
#include <QStatusBar>
#include <QTabWidget>
#include <QToolBar>

#include "MeshBuilder.h"
#include "ProjectModel.h"
#include "Templates.h"
#include "HelpTips.h"
#include "ReportExport.h"
#include "widgets/AnalysisPage.h"
#include "widgets/FindingsPanel.h"
#include "widgets/AirfoilPage.h"
#include "widgets/CasePage.h"
#include "widgets/GeometryPage.h"
#include "widgets/ResultsPage.h"
#include "widgets/Viewer3D.h"

namespace vtol::gui {

MainWindow::MainWindow(ProjectModel* model, QWidget* parent) : QMainWindow(parent), model_(model) {
    tabs_ = new QTabWidget;
    geom_ = new GeometryPage(model_);
    cases_ = new CasePage(model_);
    airfoil_ = new AirfoilPage(model_);
    results_ = new ResultsPage(model_);
    fields_ = new FieldsPage(model_);
    analysis_ = new AnalysisPage(model_);
    tabs_->addTab(geom_, tr("Геометрия"));
    tabs_->addTab(cases_, tr("Режимы"));
    tabs_->addTab(airfoil_, tr("Профили"));
    tabs_->addTab(results_, tr("Результаты"));
    tabs_->addTab(analysis_, tr("Анализ"));
    tabs_->addTab(fields_, tr("3D-поля"));
    setCentralWidget(tabs_);

    log_ = new QPlainTextEdit;
    log_->setReadOnly(true);
    log_->setMaximumBlockCount(5000);
    auto* dock = new QDockWidget(tr("Журнал"));
    dock->setObjectName("log");
    dock->setWidget(log_);
    addDockWidget(Qt::BottomDockWidgetArea, dock);
    findings_ = new FindingsPanel(model_);
    findingsDock_ = new QDockWidget(tr("Замечания к конструкции"));
    findingsDock_->setObjectName("findings");
    findingsDock_->setWidget(findings_);
    addDockWidget(Qt::BottomDockWidgetArea, findingsDock_);
    tabifyDockWidget(dock, findingsDock_);
    dock->raise();
    resizeDocks({dock}, {150}, Qt::Vertical);
    connect(findings_, &FindingsPanel::elementActivated, this, &MainWindow::activateElement);
    connect(findings_, &FindingsPanel::countChanged, this, [this](int crit, int total) {
        findingsDock_->setWindowTitle(total ? tr("Замечания к конструкции (%1%2)").arg(total).arg(crit ? tr(", критичных %1").arg(crit) : QString())
                                            : tr("Замечания к конструкции"));
        if (total) findingsDock_->raise();
    });

    progress_ = new QProgressBar;
    progress_->setMaximumWidth(220);
    progress_->setRange(0, 1000);
    progress_->setVisible(false);
    stage_ = new QLabel;
    statusBar()->addWidget(stage_, 1);
    statusBar()->addPermanentWidget(progress_);
    auto* eng = new QLabel(model_->engineIsStub() ? tr("Движок: ЗАГЛУШКА (данные не физические)") : tr("Движок: ядро vtol::core"));
    if (model_->engineIsStub()) eng->setStyleSheet("color: #b45309; font-weight: bold;");
    statusBar()->addPermanentWidget(eng);

    // Меню.
    auto* file = menuBar()->addMenu(tr("&Файл"));
    file->addAction(tr("Новый проект..."), QKeySequence::New, this, [this] {
        if (!maybeSave()) return;
        const auto ts = projectTemplates();
        QStringList items;
        for (const auto& t : ts) items << QString("%1 — %2").arg(t.title, t.description);
        bool ok = false;
        const QString pick = QInputDialog::getItem(this, tr("Новый проект"), tr("Шаблон аппарата:"), items, 1, false, &ok);
        if (ok) newFromTemplate(int(items.indexOf(pick)));
    });
    file->addAction(tr("Открыть..."), QKeySequence::Open, this, [this] {
        if (!maybeSave()) return;
        QString f = QFileDialog::getOpenFileName(this, tr("Открыть проект"), QSettings().value("lastDir").toString(),
                                                 tr("Проект VTOL (*.vtol.json *.json)"));
        if (!f.isEmpty()) openProject(f);
    });
    file->addAction(tr("Сохранить"), QKeySequence::Save, this, [this] { save(false); });
    file->addAction(tr("Сохранить как..."), QKeySequence::SaveAs, this, [this] { save(true); });
    file->addSeparator();
    file->addAction(tr("Импорт геометрии (AVL, STL, JSON)..."), this, &MainWindow::importGeometry);
    file->addAction(tr("Экспорт в AVL..."), this, &MainWindow::exportAvl);
    file->addAction(tr("Отчёт о расчёте (PDF, HTML)..."), QKeySequence(Qt::CTRL | Qt::Key_P), this, &MainWindow::exportReport);
    file->addSeparator();
    file->addAction(tr("Выход"), QKeySequence::Quit, this, &QWidget::close);

    auto* runM = menuBar()->addMenu(tr("&Расчёт"));
    auto* runA = runM->addAction(tr("Рассчитать текущий случай"), this, [this] {
        int i = cases_->currentCase();
        if (i >= 0) model_->runCase(model_->project().cases[size_t(i)]);
    });
    runA->setShortcut(Qt::Key_F5);
    auto* stopA = runM->addAction(tr("Остановить"), model_, &ProjectModel::cancelRun);
    stopA->setShortcut(Qt::Key_Escape);
    runM->addAction(tr("Очистить результаты"), model_, &ProjectModel::clearResults);

    auto* help = menuBar()->addMenu(tr("&Справка"));
    help->addAction(tr("О программе"), this, [this] {
        QMessageBox::about(this, tr("VTOL Aero"),
                           tr("<b>VTOL Aero</b> — аэродинамический анализ аппаратов VTOL.<br>"
                              "Контракт модулей v%1.%2. Интерфейс: Qt %3.<br>OpenGL: %4")
                               .arg(kContractVersionMajor).arg(kContractVersionMinor).arg(qVersion())
                               .arg(fields_->viewer()->glInfo()));
    });

    auto* tb = addToolBar(tr("Расчёт"));
    tb->setObjectName("runbar");
    tb->addAction(runA);
    tb->addAction(stopA);

    // Связи.
    connect(model_, &ProjectModel::log, this, &MainWindow::appendLog);
    connect(model_, &ProjectModel::modifiedChanged, this, &MainWindow::updateTitle);
    connect(model_, &ProjectModel::projectReset, this, &MainWindow::updateTitle);
    connect(cases_, &CasePage::runRequested, this, [this](int i) { model_->runCase(model_->project().cases[size_t(i)]); });
    connect(model_, &ProjectModel::runStarted, this, [this](const QString& id) {
        progress_->setValue(0);
        progress_->setVisible(true);
        stage_->setText(tr("Расчёт «%1»...").arg(id));
    });
    connect(model_, &ProjectModel::runProgress, this, [this](double f, const QString& s) {
        progress_->setValue(int(f * 1000));
        stage_->setText(s);
    });
    connect(model_, &ProjectModel::runFinished, this, [this](int idx) {
        progress_->setVisible(false);
        stage_->setText(tr("Готово"));
        const auto& r = model_->results()[size_t(idx)];
        if (r.caseId != AirfoilPage::kCaseId) tabs_->setCurrentWidget(results_);
    });
    connect(results_, &ResultsPage::showPointIn3D, this, [this](int r, int p) {
        fields_->showPoint(r, p);
        tabs_->setCurrentWidget(fields_);
    });

    resize(1400, 880);
    QSettings s;
    restoreGeometry(s.value("geometry").toByteArray());
    restoreState(s.value("state").toByteArray());
    updateTitle();
    if (model_->engineIsStub())
        appendLog(1, tr("Ядро не подключено: расчёты выполняет заглушка GUI, цифры не физические."));
}

void MainWindow::newFromTemplate(int index) {
    const auto ts = projectTemplates();
    if (index < 0 || index >= int(ts.size())) return;
    model_->newProject(ts[size_t(index)].project);
    appendLog(0, tr("Новый проект из шаблона «%1». Сохраните его, чтобы задать файл.").arg(ts[size_t(index)].title));
}

void MainWindow::activateElement(const QString& where) {
    if (where.startsWith("case:")) {
        const std::string id = where.mid(5).toStdString();
        for (int i = 0; i < int(model_->results().size()); ++i)
            if (model_->results()[size_t(i)].caseId == id) { results_->selectResult(i); tabs_->setCurrentWidget(results_); }
        return;
    }
    const QString layer = QString::fromStdString(meshNameFor(where.toStdString()));
    const QString hl = where == "aircraft" ? QString() : layer;
    fields_->highlightElement(hl);
    geom_->preview()->setHighlight(hl);
    geom_->selectElement(where);
    if (tabs_->currentWidget() != fields_) tabs_->setCurrentWidget(geom_);
}

bool MainWindow::openProject(const QString& path) {
    QString err;
    if (!model_->open(path, &err)) {
        QMessageBox::warning(this, tr("Открыть проект"), err);
        return false;
    }
    QSettings().setValue("lastDir", QFileInfo(path).absolutePath());
    QSettings().setValue("lastProject", QFileInfo(path).absoluteFilePath());
    return true;
}

bool MainWindow::save(bool as) {
    QString path = model_->path();
    if (as || path.isEmpty()) {
        path = QFileDialog::getSaveFileName(this, tr("Сохранить проект"), path.isEmpty() ? "project.vtol.json" : path,
                                            tr("Проект VTOL (*.vtol.json)"));
        if (path.isEmpty()) return false;
    }
    QString err;
    if (!model_->save(path, &err)) {
        QMessageBox::warning(this, tr("Сохранить"), err);
        return false;
    }
    QSettings().setValue("lastProject", QFileInfo(path).absoluteFilePath());
    return true;
}

bool MainWindow::maybeSave() {
    if (!model_->modified()) return true;
    auto r = QMessageBox::question(this, tr("Несохранённые изменения"), tr("Сохранить изменения проекта?"),
                                   QMessageBox::Save | QMessageBox::Discard | QMessageBox::Cancel);
    if (r == QMessageBox::Cancel) return false;
    return r == QMessageBox::Discard || save(false);
}

void MainWindow::importGeometry() {
    QString f = QFileDialog::getOpenFileName(this, tr("Импорт геометрии"), QSettings().value("lastDir").toString(),
                                             tr("Геометрия (*.avl *.stl *.json)"));
    if (f.isEmpty()) return;
    try {
        Aircraft imported = model_->engine().importGeometry(f.toStdString());
        if (f.endsWith(".stl", Qt::CaseInsensitive)) {  // STL — добавить телом к текущей модели
            auto& ac = model_->aircraftMutable();
            for (auto& b : imported.bodies) ac.bodies.push_back(b);
            model_->notifyAircraftEdited();
            geom_->reload();
        } else {
            model_->setAircraft(imported);
            geom_->reload();
        }
        appendLog(0, tr("Импортировано: %1").arg(QFileInfo(f).fileName()));
    } catch (const std::exception& e) {
        QMessageBox::warning(this, tr("Импорт"), QString::fromUtf8(e.what()));
    }
}

void MainWindow::exportAvl() {
    QString f = QFileDialog::getSaveFileName(this, tr("Экспорт в AVL"), "aircraft.avl", "AVL (*.avl)");
    if (f.isEmpty()) return;
    try { model_->engine().exportAvl(model_->aircraft(), f.toStdString()); }
    catch (const std::exception& e) { QMessageBox::warning(this, tr("Экспорт"), QString::fromUtf8(e.what())); }
}

void MainWindow::exportReport() {
    if (model_->results().empty()) {
        QMessageBox::information(this, tr("Отчёт"), tr("Посчитанных случаев нет: сначала запустите расчёт на вкладке «Режимы»."));
        return;
    }
    ReportDialog dlg(model_, this);
    QSettings st;
    dlg.setReferencesPath(st.value("reportRefs").toString());
    if (dlg.exec() != QDialog::Accepted) return;
    st.setValue("reportRefs", dlg.referencesPath());
    const QString base = model_->path().isEmpty() ? QString("report") : QFileInfo(model_->path()).completeBaseName().remove(".vtol");
    const QString dir = st.value("lastDir").toString();
    QString selected;
    const QString f = QFileDialog::getSaveFileName(this, tr("Сохранить отчёт"), QDir(dir).filePath(base + "_report.pdf"),
                                                   tr("PDF (*.pdf);;HTML — открывается в браузере (*.html)"), &selected);
    if (f.isEmpty()) return;
    QString path = f;
    if (!path.endsWith(".pdf", Qt::CaseInsensitive) && !path.endsWith(".html", Qt::CaseInsensitive) && !path.endsWith(".htm", Qt::CaseInsensitive))
        path += selected.startsWith("HTML") ? ".html" : ".pdf";
    QString err;
    core::ReportDocument doc;
    QApplication::setOverrideCursor(Qt::WaitCursor);
    const bool ok = exportProjectReport(*model_, path, dlg.selectedResults(), dlg.referencesPath(), dlg.title(), &err, &doc);
    QApplication::restoreOverrideCursor();
    if (!ok) {
        QMessageBox::warning(this, tr("Отчёт"), err);
        return;
    }
    appendLog(0, tr("Отчёт сохранён: %1 (сверок в допуске %2, вне допуска %3, условия не совпадают %4; предупреждений %5, ошибок %6)")
                     .arg(path).arg(doc.comparisonsPassed).arg(doc.comparisonsFailed).arg(doc.comparisonsMismatched).arg(doc.warnings).arg(doc.errors));
}

void MainWindow::updateTitle() {
    QString name = model_->path().isEmpty() ? tr("без имени") : QFileInfo(model_->path()).fileName();
    setWindowTitle(QString("%1%2 — VTOL Aero").arg(name, model_->modified() ? "*" : ""));
}

void MainWindow::appendLog(int level, const QString& text) {
    static const char* tag[] = {"", "⚠ ", "✖ "};
    log_->appendPlainText(QString("%1  %2%3").arg(QDateTime::currentDateTime().toString("HH:mm:ss"), tag[std::clamp(level, 0, 2)], text));
    if (level >= 1) statusBar()->showMessage(text, 6000);
}

void MainWindow::closeEvent(QCloseEvent* e) {
    if (!maybeSave()) { e->ignore(); return; }
    QSettings s;
    s.setValue("geometry", saveGeometry());
    s.setValue("state", saveState());
    e->accept();
}

}  // namespace vtol::gui
