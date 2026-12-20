// main.cpp — точка входа vtol_gui.
//   vtol_gui [проект.vtol.json]
//   vtol_gui проект.vtol.json --screenshots <папка>   — самопроверка: прогон кейсов и снимки всех вкладок.
//   vtol_gui --template <0..3>                         — новый проект из шаблона (0 пустой, 1 самолёт, 2 квадро, 3 tilt-rotor).
//   vtol_gui --stub                                    — заглушка вместо ядра (данные не физические).
#include <QApplication>
#include <QCheckBox>
#include <QDir>
#include <QFileInfo>
#include <QSettings>
#include <QSurfaceFormat>
#include <QTabWidget>
#include <QTimer>
#include <functional>
#include <memory>

#include "HelpTips.h"
#include "MainWindow.h"
#include "ProjectModel.h"
#include "widgets/AirfoilPage.h"
#include "widgets/FindingsPanel.h"
#include <QTreeWidget>
#include "widgets/PlotWidget.h"
#include "widgets/ResultsPage.h"
#include "widgets/Viewer3D.h"

#include "stub/StubEngine.h"
#include "vtol/engine.hpp"

using namespace vtol::gui;

namespace {
// Последовательность шагов самопроверки: каждый шаг вызывает next(), когда закончил.
struct Script {
    std::vector<std::function<void(std::function<void()>)>> steps;
    size_t i = 0;
    void next() {
        if (i >= steps.size()) { QCoreApplication::exit(0); return; }  // без closeEvent и диалогов
        auto s = steps[i++];
        QTimer::singleShot(250, [this, s] { s([this] { next(); }); });
    }
};
}  // namespace

int main(int argc, char** argv) {
    QSurfaceFormat fmt;
    fmt.setVersion(3, 3);
    fmt.setProfile(QSurfaceFormat::CoreProfile);
    fmt.setDepthBufferSize(24);
    fmt.setSamples(4);
    QSurfaceFormat::setDefaultFormat(fmt);
    QApplication app(argc, argv);
    QApplication::setOrganizationName("VTOL");
    QApplication::setApplicationName("VTOL Aero");
    QApplication::setStyle("Fusion");

    const QStringList args = app.arguments();
    // --stub: заглушка вместо ядра (показ окна, пока решатели физики не подключены).
#ifdef VTOL_GUI_HAVE_CORE
    const bool stub = args.contains("--stub");
    ProjectModel model(stub ? createStubEngine() : vtol::core::createEngine(), stub);
#else
    ProjectModel model(createStubEngine(), true);
#endif
    installHelpTips();  // справка для новичков во всплывающих подсказках
    MainWindow w(&model);

    QString project, shots;
    int tmpl = -1;
    for (int k = 1; k < args.size(); ++k) {
        if (args[k] == "--screenshots" && k + 1 < args.size()) shots = args[++k];
        else if (args[k] == "--template" && k + 1 < args.size()) tmpl = args[++k].toInt();
        else if (!args[k].startsWith("--")) project = args[k];
    }
    if (tmpl >= 0) w.newFromTemplate(tmpl);
    else {
        if (project.isEmpty()) project = QSettings().value("lastProject").toString();
        if (!project.isEmpty() && QFileInfo::exists(project)) w.openProject(project);
        else model.newProject();
    }
    w.show();

    if (shots.isEmpty()) return app.exec();

    // ---- Самопроверка со снимками ----
    QDir().mkpath(shots);
    auto snap = [&](const QString& name) { w.grab().save(QDir(shots).filePath(name + ".png")); };
    auto waitRun = [&](std::function<void()> done) {
        auto c = std::make_shared<QMetaObject::Connection>();
        *c = QObject::connect(&model, &ProjectModel::runFinished, [c, done](int) { QObject::disconnect(*c); QTimer::singleShot(300, done); });
    };
    Script sc;
    w.resize(1500, 920);
    sc.steps.push_back([&](auto done) { w.tabs()->setCurrentIndex(0); QTimer::singleShot(400, [&, done] { snap("01_geometry"); done(); }); });
    sc.steps.push_back([&](auto done) { w.tabs()->setCurrentIndex(1); snap("02_cases"); done(); });
    sc.steps.push_back([&](auto done) {
        if (model.project().cases.empty()) { done(); return; }
        waitRun(done);
        model.runCase(model.project().cases[0]);
    });
    sc.steps.push_back([&](auto done) { snap("03_results_series"); done(); });
    sc.steps.push_back([&](auto done) { w.resultsPage()->setPlotMode(0, "CD", "CL"); snap("04_results_polar"); done(); });
    sc.steps.push_back([&](auto done) { w.resultsPage()->setPlotMode(1); snap("05_results_spanload"); done(); });
    sc.steps.push_back([&](auto done) {
        if (!model.results().empty()) w.fieldsPage()->showPoint(0, int(model.results()[0].points.size()) / 2);
        w.tabs()->setCurrentIndex(4);
        QTimer::singleShot(500, [&, done] { snap("06_fields_cp"); done(); });
    });
    sc.steps.push_back([&](auto done) {
        w.fieldsPage()->findChildren<QCheckBox*>().at(1)->setChecked(true);  // CAD-оболочка
        QTimer::singleShot(1500, [&, done] { snap("07_fields_cad"); done(); });
    });
    sc.steps.push_back([&](auto done) {
        w.tabs()->setCurrentIndex(2);
        w.airfoilPage()->run();  // по одному расчёту на каждое Re — ждём, пока страница не закончит все
        auto* t = new QTimer(&w);
        QObject::connect(t, &QTimer::timeout, [&w, &model, t, done] {
            if (w.airfoilPage()->busy() || model.running()) return;
            t->deleteLater();
            QTimer::singleShot(300, done);
        });
        t->start(100);
    });
    sc.steps.push_back([&](auto done) { snap("08_airfoil"); done(); });
    sc.steps.push_back([&](auto done) {
        if (model.project().cases.size() < 2) { done(); return; }
        waitRun(done);
        model.runCase(model.project().cases[1]);
    });
    sc.steps.push_back([&](auto done) {
        w.resultsPage()->setPlotMode(2);
        snap("09_hover_rotor");
        done();
    });
    sc.steps.push_back([&](auto done) {  // 3D висения: винты в положении 90°
        const int last = int(model.results().size()) - 1;
        if (last >= 0) w.fieldsPage()->showPoint(last, 0);
        w.tabs()->setCurrentIndex(4);
        QTimer::singleShot(600, [&, done] { snap("10_fields_hover"); done(); });
    });
    sc.steps.push_back([&](auto done) {  // замечание → подсветка узла
        auto* t = w.findingsPanel()->tree();
        if (t->topLevelItemCount()) {
            t->setCurrentItem(t->topLevelItem(0));
            w.tabs()->setCurrentIndex(4);
            if (!model.results().empty()) w.fieldsPage()->showPoint(0, 14);
            w.activateElement(t->topLevelItem(0)->data(0, Qt::UserRole).toString());
            w.tabs()->setCurrentIndex(4);
        }
        QTimer::singleShot(600, [&, done] { snap("11_findings"); done(); });
    });
    sc.steps.push_back([&](auto done) { w.tabs()->setCurrentIndex(0); QTimer::singleShot(400, [&, done] { snap("12_geometry_tree"); done(); }); });
    // Шум винтов (решатель noise физики, если зарегистрирован): висение второго кейса.
    auto haveNoise = [&] {
        for (const auto& si : model.engine().solvers()) if (si.id == "noise") return true;
        return false;
    };
    sc.steps.push_back([&](auto done) {
        if (!haveNoise() || model.project().cases.size() < 2) { done(); return; }
        vtol::RunCase rc = model.project().cases[1];
        rc.id += "_noise";
        rc.solverId = "noise";
        rc.sweeps.clear();
        rc.options = {{"distance", "10"}};
        waitRun(done);
        model.runCase(rc);
    });
    sc.steps.push_back([&](auto done) {
        if (!haveNoise()) { done(); return; }
        w.tabs()->setCurrentIndex(3);
        w.resultsPage()->setPlotMode(3);
        snap("13_noise_spectrum");
        w.resultsPage()->setPlotMode(4);
        snap("14_noise_directivity");
        const int last = int(model.results().size()) - 1;
        if (last >= 0) w.fieldsPage()->showPoint(last, 0);
        w.tabs()->setCurrentIndex(4);
        QTimer::singleShot(600, [&, done] { snap("15_noise_ground"); done(); });
    });
    sc.next();
    return app.exec();
}
