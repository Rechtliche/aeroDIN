// test_gui.cpp — тесты логики GUI без окна (QT_QPA_PLATFORM=offscreen).
// Проверяют числа, а не «не упало»: геометрию сеток, единицы, разбор ввода, модель проекта,
// доставку событий движка в UI-поток, отмену, отбор пустых величин результата.
#include <QDoubleSpinBox>
#include <QFile>
#include <QJsonDocument>
#include <QJsonObject>
#include <QSignalSpy>
#include <QTemporaryDir>
#include <QTest>
#include <QThread>
#include <cmath>
#include <cstring>

#include "ContractInit.h"
#include "MeshBuilder.h"
#include "ProjectModel.h"
#include "stub/StubEngine.h"
#include "Templates.h"
#include "vtol/engine.hpp"
#include "widgets/AirfoilPage.h"
#include "widgets/CasePage.h"
#include "widgets/FindingsPanel.h"
#include "widgets/GeometryPage.h"
#include "widgets/Viewer3D.h"
#include <QLineEdit>
#include <QTreeWidget>
#include "widgets/PlotWidget.h"
#include "widgets/ResultsPage.h"
#include "widgets/TableUtil.h"

using namespace vtol;
using namespace vtol::gui;

namespace {
const QString kProject = QStringLiteral(VTOL_DATA_DIR "/vtol_tilt_tri_rev7.4.vtol.json");

std::unique_ptr<ProjectModel> openModel() {
    auto m = std::make_unique<ProjectModel>(createStubEngine(), true);
    QString err;
    if (!m->open(kProject, &err)) qWarning() << err;
    return m;
}

bool waitFinished(QSignalSpy& spy, int ms = 20000) { return spy.count() > 0 || spy.wait(ms); }
}  // namespace

class GuiTests : public QObject {
    Q_OBJECT
private slots:
    // ---- MeshBuilder ----
    void naca4412Shape() {
        auto xy = nacaCoords("NACA 4412", 80);
        QCOMPARE(int(xy.size()), 161);
        QVERIFY(std::abs(xy.front()[0] - 1) < 1e-9 && std::abs(xy.back()[0] - 1) < 1e-9);  // обход Selig: ЗК → ЗК
        QVERIFY(std::abs(xy.front()[1]) < 2e-3 && std::abs(xy.back()[1]) < 2e-3);           // замкнутая ЗК
        double minX = 1, maxT = 0, maxC = 0, xc = 0;
        const size_t n = 80;
        for (auto& p : xy) minX = std::min(minX, p[0]);
        for (size_t i = 0; i <= n; ++i) {  // верх i ↔ низ того же x (обход симметричен по индексу)
            const auto& up = xy[n - i];
            const auto& lo = xy[n + i];
            maxT = std::max(maxT, std::hypot(up[0] - lo[0], up[1] - lo[1]));
            double c = 0.5 * (up[1] + lo[1]);
            if (c > maxC) { maxC = c; xc = 0.5 * (up[0] + lo[0]); }
        }
        QVERIFY(minX < 1e-6);
        QVERIFY2(std::abs(maxT - 0.12) < 0.002, qPrintable(QString::number(maxT)));
        QVERIFY2(std::abs(maxC - 0.04) < 0.001, qPrintable(QString::number(maxC)));
        QVERIFY2(std::abs(xc - 0.4) < 0.03, qPrintable(QString::number(xc)));
    }

    void rotorTiltPose() {
        Rotor r;
        r.hub = {0.228, 0.75, 0.172};
        r.tiltPivot = {0.35, 0.75, 0.172};
        Vec3 hub, ax;
        rotorPose(r, 0, hub, ax);
        QVERIFY(std::abs(ax.x + 1) < 1e-12 && std::abs(ax.z) < 1e-12);
        QVERIFY((hub - r.hub).norm() < 1e-12);
        rotorPose(r, 90, hub, ax);  // висение: тяга вверх (+z), втулка над осью наклона
        QVERIFY(std::abs(ax.z - 1) < 1e-12 && std::abs(ax.x) < 1e-12);
        QVERIFY((hub - Vec3{0.35, 0.75, 0.172 + 0.122}).norm() < 1e-12);
    }

    void wingMeshMatchesProject() {
        auto m = openModel();
        const auto& wing = m->aircraft().surfaces.at(0);
        FieldMesh fm = surfaceMesh(wing);
        double ymin = 1e9, ymax = -1e9, xmin = 1e9, xmax = -1e9;
        for (auto& p : fm.points) { ymin = std::min(ymin, p.y); ymax = std::max(ymax, p.y); xmin = std::min(xmin, p.x); xmax = std::max(xmax, p.x); }
        QVERIFY(std::abs(ymax - 1.5) < 1e-9 && std::abs(ymin + 1.5) < 1e-9);  // размах 3 м
        QVERIFY2(std::abs(xmin - 0.7) < 0.002, qPrintable(QString::number(xmin)));  // носок корня (установка +2°)
        QVERIFY2(std::abs(xmax - 1.084) < 0.002, qPrintable(QString::number(xmax)));  // ЗК корня 1084 мм по чертежу
        QCOMPARE(fm.pointScalars.at("x/c").size(), fm.points.size());
        for (auto& c : fm.cells) for (int i : c) QVERIFY(i >= 0 && size_t(i) < fm.points.size());
    }

    void stlBinaryMillimetres() {
        QTemporaryDir d;
        QString path = d.filePath("t.stl");
        QFile f(path);
        QVERIFY(f.open(QIODevice::WriteOnly));
        char header[80] = {};
        f.write(header, 80);
        quint32 n = 1;
        f.write(reinterpret_cast<char*>(&n), 4);
        float tri[12] = {0, 0, 1, 0, 0, 0, 1000, 0, 0, 0, 3000, 0};
        f.write(reinterpret_cast<char*>(tri), 48);
        quint16 attr = 0;
        f.write(reinterpret_cast<char*>(&attr), 2);
        f.close();
        StlMesh m = loadStl(path);
        QVERIFY(m.error.isEmpty());
        QCOMPARE(int(m.triangles()), 1);
        QVERIFY(std::abs(m.bboxMax[1] - 3.0f) < 1e-6f);  // мм → м
        StlMesh m1 = loadStl(path, 1.0);
        QVERIFY(std::abs(m1.bboxMax[1] - 3000.0f) < 1e-3f);
    }

    void stlAscii() {
        QTemporaryDir d;
        QString path = d.filePath("a.stl");
        QFile f(path);
        QVERIFY(f.open(QIODevice::WriteOnly | QIODevice::Text));
        f.write("solid t\nfacet normal 0 0 1\nouter loop\nvertex 0 0 0\nvertex 1 0 0\nvertex 0 2.5 0\nendloop\nendfacet\nendsolid t\n");
        f.close();
        StlMesh m = loadStl(path);
        QCOMPARE(int(m.triangles()), 1);
        QVERIFY(std::abs(m.bboxMax[1] - 2.5f) < 1e-6f);  // метры остаются метрами
        QVERIFY(!loadStl(d.filePath("нет.stl")).error.isEmpty());
    }

    // ---- ввод ----
    void parseNumbers() {
        bool ok = false;
        QCOMPARE(parseNum("1,5", &ok), 1.5);
        QVERIFY(ok);
        QCOMPARE(parseNum(" -0.25 ", &ok), -0.25);
        parseNum("abc", &ok);
        QVERIFY(!ok);
    }

    void isaAtmosphere() {
        auto a0 = Atmosphere::isa(0), a1 = Atmosphere::isa(1000);
        QVERIFY(std::abs(a0.rho - 1.225) < 1e-3);
        QVERIFY(std::abs(a1.rho - 1.112) < 2e-3);
        QVERIFY(std::abs(a0.a - 340.3) < 0.2);
    }

    // ---- результаты → таблица и графики ----
    void pointVariablesAndEmptyFields() {
        PointResult p;
        p.condition.alphaDeg = 4;
        p.coeffs.CL = 0.5;
        p.coeffs.CD = 0.05;
        auto v = pointVariables(p);
        auto get = [&](const QString& n) { for (auto& [k, x] : v) if (k == n) return x; return qQNaN(); };
        QCOMPARE(get("α, °"), 4.0);
        QCOMPARE(get("K = CL/CD"), 10.0);
        QVERIFY(std::isnan(get("CLα")));  // производные не считались — величины нет
        VarRows rows{v, v};
        QStringList shown = shownVariables(rows, false);
        QVERIFY(shown.contains("CL") && shown.contains("α, °") && shown.contains("β, °"));
        QVERIFY(!shown.contains("CY") && !shown.contains("Fx, Н"));  // нули во всех точках скрыты
        QVERIFY(shownVariables(rows, true).contains("CY"));
    }

    // v0.4: Coefficients.filled различает «0» и «не считалось».
    void coefficientsFilledV04() {
        PointResult p;
        p.condition.alphaDeg = 0;
        p.coeffs.CL = 0;            // посчитан и равен нулю — должен показываться
        p.coeffs.CD = 0.02;
        p.coeffs.CY = 0;            // не посчитан
        p.coeffs.filled = Coefficients::kCL | Coefficients::kCD;
        auto v = pointVariables(p);
        auto has = [&](const QString& n) { for (auto& [k, x] : v) if (k == n) return true; return false; };
        QVERIFY(has("CL") && has("CD") && has("K = CL/CD"));
        QVERIFY(!has("CY") && !has("Cm (тангаж)") && !has("CDi"));
        const QStringList comp = computedVariables(p);
        QCOMPARE(comp, QStringList({"CL", "CD"}));
        VarRows rows{v, v};
        QVERIFY(shownVariables(rows, false, comp).contains("CL"));   // ноль, но посчитан
        QVERIFY(!shownVariables(rows, false).contains("CL"));        // без флагов — старая эвристика
        PointResult old;                                             // решатель до v0.4
        old.coeffs.CL = 0.3;
        QVERIFY(computedVariables(old).isEmpty());
        bool cy = false;
        for (auto& [k, x] : pointVariables(old)) if (k == "CY") cy = true;
        QVERIFY(cy);
    }

    void airfoilReListParsing() {
        QString err;
        auto r = AirfoilPage::parseReList("200000, 3e5; 500 000, 200000", &err);
        QCOMPARE(int(r.size()), 3);
        QCOMPARE(r[0], 200000.0);
        QCOMPARE(r[1], 300000.0);
        QCOMPARE(r[2], 500000.0);
        QVERIFY(AirfoilPage::parseReList("200000, -5", &err).empty() && err.contains("-5"));
        err.clear();
        QVERIFY(AirfoilPage::parseReList(" , ", &err).empty() && !err.isEmpty());
        QVERIFY(AirfoilPage::parseReList("abc", &err).empty());
    }

    void airfoilPolarFromPoints() {
        CaseResult r;
        for (double a : {4.0, -2.0, 0.0}) {  // нарочно не по порядку
            PointResult p;
            p.condition.alphaDeg = a;
            p.coeffs.CL = 0.1 * a + 0.4;
            p.coeffs.CD = 0.01;
            p.coeffs.filled = Coefficients::kCL | Coefficients::kCD;   // Cm не посчитан
            r.points.push_back(p);
        }
        PointResult bad;
        bad.status = Status::NotConverged;
        bad.condition.alphaDeg = 20;
        r.points.push_back(bad);
        auto pts = AirfoilPage::polarPoints(r);
        QCOMPARE(int(pts.size()), 3);                                  // несошедшаяся точка выкинута
        QCOMPARE(pts[0].alphaDeg, -2.0);
        QCOMPARE(pts[2].alphaDeg, 4.0);
        QVERIFY(std::abs(pts[2].cl - 0.8) < 1e-12);
        QVERIFY(std::isnan(pts[0].cm));                                // Cm не считался — не рисуем ноль
        // Точки поляры из polars[] важнее коэффициентов.
        PointResult q;
        Polar pol;
        PolarPoint pp;
        pp.alphaDeg = 2;
        pp.cl = 0.6;
        pp.cd = 0.012;
        pp.cm = -0.09;
        pol.points.push_back(pp);
        q.polars.push_back(pol);
        q.coeffs.CL = 99;
        CaseResult r2;
        r2.points.push_back(q);
        auto p2 = AirfoilPage::polarPoints(r2);
        QCOMPARE(int(p2.size()), 1);
        QCOMPARE(p2[0].cl, 0.6);
        QCOMPARE(p2[0].cm, -0.09);
    }

    void airfoilCpSources() {
        PointResult p;
        QVERIFY(AirfoilPage::pointCp(p).empty());
        FieldMesh f;
        f.points = {{0, 0, 0}, {1, 0, 0}};
        f.pointScalars["Cp"] = {1.0, 0.1};
        p.fields.push_back(f);
        QCOMPARE(int(AirfoilPage::pointCp(p).size()), 2);
        Polyline other;
        other.name = "wake";
        other.points = {{0, 0, 0}};
        other.scalar = {5.0};
        Polyline cp;
        cp.name = "Cp_upper";
        cp.points = {{0, 0, 0}, {0.5, 0, 0}, {1, 0, 0}};
        cp.scalar = {1.0, -0.8, 0.2};
        p.lines = {other, cp};
        auto c = AirfoilPage::pointCp(p);                                // линия с «cp» в имени важнее поля
        QCOMPARE(int(c.size()), 3);
        QCOMPARE(c[1].first, 0.5);
        QCOMPARE(c[1].second, -0.8);
        Polar pol;
        pol.cpX = {0, 1};
        pol.cp = {1, 0};
        p.polars.push_back(pol);
        QCOMPARE(int(AirfoilPage::pointCp(p).size()), 2);                // Polar.cp важнее всего
    }

    // Страница «Профили» через модель: два Re → два RunCase с Sweep по α и ключами panel2d из контракта.
    void airfoilPageRunsOnePolarPerRe() {
        auto m = std::make_unique<ProjectModel>(createStubEngine(), true);
        m->newProject();
        AirfoilPage page(m.get());
        auto* re = page.findChild<QLineEdit*>();
        QVERIFY(re);
        re->setText("200000, 500000");
        QSignalSpy fin(m.get(), &ProjectModel::runFinished);
        page.run();
        QVERIFY(page.busy());
        QTRY_VERIFY_WITH_TIMEOUT(!page.busy() && !m->running(), 20000);
        QCOMPARE(fin.count(), 2);
        QCOMPARE(page.plot(0)->series().size(), 2);
        QCOMPARE(page.plot(4)->series().size(), 2);                      // Cp из линий точки
        QVERIFY(page.plot(0)->series()[0].pts.size() >= 40);             // −6…18 через 0.5 = 49 точек
        const auto& r = m->results();
        auto it = std::find_if(r.begin(), r.end(), [](const CaseResult& x) { return x.caseId == AirfoilPage::kCaseId; });
        QVERIFY(it != r.end());
        QCOMPARE(int(it->points.size()), 49);
        QCOMPARE(it->points.front().polars.front().Re, 500000.0);       // последний Re
        QVERIFY(it->points.front().coeffs.has(Coefficients::kCL));
    }

    void plotCsvExport() {
        PlotWidget w;
        w.setAxisLabels("a", "b");
        w.addSeries({"s1", {{1, 2}, {3, 4}}, {}});
        QTemporaryDir d;
        QVERIFY(w.exportCsv(d.filePath("p.csv")));
        QFile f(d.filePath("p.csv"));
        QVERIFY(f.open(QIODevice::ReadOnly));
        QCOMPARE(QString::fromUtf8(f.readAll()), QString("series,a,b\n\"s1\",1,2\n\"s1\",3,4\n"));
        QCOMPARE(w.series().at(0).color, PlotWidget::paletteColor(0));
    }

    // ---- модель проекта ----
    void openRealProject() {
        auto m = openModel();
        const auto& ac = m->aircraft();
        QCOMPARE(QString::fromStdString(ac.revision), QString("7.4"));
        QCOMPARE(int(ac.surfaces.size()), 2);
        QCOMPARE(int(ac.rotors.size()), 3);
        QCOMPARE(int(m->project().cases.size()), 2);
        QVERIFY(std::abs(ac.refArea - 0.95) < 1e-12);
        QVERIFY(!m->modified());
    }

    void saveReloadRoundTrip() {
        auto m = openModel();
        QTemporaryDir d;
        const QString out = d.filePath("rt.vtol.json");
        QString err;
        QVERIFY2(m->save(out, &err), qPrintable(err));
        auto m2 = std::make_unique<ProjectModel>(createStubEngine(), true);
        QVERIFY(m2->open(out, &err));
        const auto &a = m->aircraft(), &b = m2->aircraft();
        QCOMPARE(a.surfaces.size(), b.surfaces.size());
        for (size_t i = 0; i < a.surfaces.size(); ++i)
            for (size_t j = 0; j < a.surfaces[i].sections.size(); ++j) {
                QVERIFY((a.surfaces[i].sections[j].leadingEdge - b.surfaces[i].sections[j].leadingEdge).norm() < 1e-12);
                QCOMPARE(a.surfaces[i].sections[j].chord, b.surfaces[i].sections[j].chord);
            }
        for (size_t i = 0; i < a.rotors.size(); ++i) QCOMPARE(a.rotors[i].diameter, b.rotors[i].diameter);
        QCOMPARE(m2->project().cases.at(0).sweeps.size(), size_t(1));
        QCOMPARE(m2->project().cases.at(0).sweeps[0].to, 14.0);
        QCOMPARE(m2->project().cases.at(1).base.rotors.at("rear").thrustN, 53.6);
        QFile f(out);
        QVERIFY(f.open(QIODevice::ReadOnly));
        auto root = QJsonDocument::fromJson(f.readAll()).object();
        QVERIFY(root.contains("reference") && root.contains("assumptions"));  // чужие ключи не теряются
    }

    void runEventsArriveInUiThread() {
        auto m = openModel();
        QSignalSpy fin(m.get(), &ProjectModel::runFinished);
        QSignalSpy prog(m.get(), &ProjectModel::runProgress);
        bool inUi = false;
        connect(m.get(), &ProjectModel::runFinished, this, [&] { inUi = QThread::currentThread() == qApp->thread(); });
        QVERIFY(m->runCase(m->project().cases.at(0)));
        QVERIFY(m->running());
        QVERIFY(!m->runCase(m->project().cases.at(0)));  // второй запуск, пока идёт первый, — отказ
        QVERIFY(waitFinished(fin));
        QVERIFY(inUi);
        QVERIFY(prog.count() >= 1);
        QVERIFY(!m->running());
        QCOMPARE(int(m->results().size()), 1);
        QCOMPARE(int(m->results()[0].points.size()), 19);  // α от −4 до 14 шаг 1
        QCOMPARE(m->results()[0].points[4].condition.alphaDeg, 0.0);
        QVERIFY(!m->modified());  // расчёт не меняет файл проекта
    }

    void cancelStopsRun() {
        auto m = openModel();
        RunCase rc = m->project().cases.at(0);
        rc.sweeps = {sweep(Sweep::Param::Alpha, "", -10, 10, 0.01)};  // 2001 точка ≈ 30 с
        QSignalSpy fin(m.get(), &ProjectModel::runFinished);
        QVERIFY(m->runCase(rc));
        QTest::qWait(100);
        m->cancelRun();
        QVERIFY(waitFinished(fin, 5000));
        const auto& r = m->results().at(0);
        QCOMPARE(int(r.status), int(Status::Cancelled));
        QVERIFY(r.points.size() < 2001);
    }

    void zeroAirspeedHasNoWingCoefficients() {
        auto m = openModel();
        RunCase rc = m->project().cases.at(0);
        rc.sweeps.clear();
        rc.base.airspeed = 0;
        auto r = m->engine().runBlocking(m->aircraft(), rc);
        QCOMPARE(int(r.points.size()), 1);
        QCOMPARE(r.points[0].coeffs.CL, 0.0);
        QVERIFY(r.points[0].spanLoads.empty() && r.points[0].fields.empty());
    }

    // ---- виджеты ----
    void casePageLoadDoesNotModify() {
        auto m = openModel();
        CasePage page(m.get());
        QVERIFY(!m->modified());  // загрузка формы не должна менять проект
        auto spins = page.findChildren<QDoubleSpinBox*>();
        QVERIFY(!spins.isEmpty());
        QDoubleSpinBox* V = nullptr;
        for (auto* s : spins) if (s->suffix() == " м/с" && std::abs(s->value() - 20) < 1e-9) { V = s; break; }
        QVERIFY(V);
        V->setValue(25);
        QVERIFY(m->modified());
        QCOMPARE(m->project().cases.at(0).base.airspeed, 25.0);
    }

    void resultsPagePlots() {
        auto m = openModel();
        ResultsPage page(m.get());
        QSignalSpy fin(m.get(), &ProjectModel::runFinished);
        m->runCase(m->project().cases.at(0));
        QVERIFY(waitFinished(fin));
        QCoreApplication::processEvents();
        QCOMPARE(page.plot()->series().size(), 1);
        QCOMPARE(page.plot()->series()[0].pts.size(), 19);
        QCOMPARE(page.plot()->series()[0].pts[0].x(), -4.0);  // X по умолчанию — меняющийся параметр (α)
        page.setPlotMode(1);
        QCOMPARE(page.plot()->series().size(), 2);  // крыло и V-оперение
        page.setPlotMode(0, "CD", "CL");
        QCOMPARE(page.plot()->series()[0].pts.size(), 19);
    }

    // ---- контракт v0.3: любая схема ----
    void templatesAreValid() {
        auto ts = projectTemplates();
        QCOMPARE(int(ts.size()), 4);
        auto eng = createStubEngine();
        for (size_t i = 1; i < ts.size(); ++i) {
            const auto& p = ts[i].project;
            auto problems = eng->validate(p.aircraft);
            if (p.aircraft.surfaces.empty()) problems.erase(std::remove(problems.begin(), problems.end(), "Нет несущих поверхностей"), problems.end());
            QVERIFY2(problems.empty(), qPrintable(ts[i].title + ": " + (problems.empty() ? QString() : QString::fromStdString(problems.front()))));
            QVERIFY(!p.cases.empty());
            for (const auto& c : p.cases)
                for (const auto& [id, st] : c.base.rotors) {
                    bool known = false;
                    for (const auto& r : p.aircraft.rotors) known |= r.id == id;
                    QVERIFY2(known, qPrintable(QString::fromStdString(c.id + ": " + id)));
                }
            auto r = eng->runBlocking(p.aircraft, p.cases[0]);
            QVERIFY(!r.points.empty());
        }
    }

    void quadRotorsPointUp() {
        const auto ts = projectTemplates();  // держим вектор: ссылка на временный объект висела бы
        const auto& ac = ts[2].project.aircraft;
        QCOMPARE(int(ac.rotors.size()), 4);
        int spinSum = 0;
        for (const auto& r : ac.rotors) {
            Vec3 hub, ax;
            rotorPose(r, 0, hub, ax);
            QVERIFY(std::abs(ax.z - 1) < 1e-12);
            spinSum += r.spin;
        }
        QCOMPARE(spinSum, 0);  // пары вращаются навстречу — реактивные моменты компенсируются
    }

    void nacelleTiltsWithRotor() {
        const auto ts = projectTemplates();
        const auto& ac = ts[3].project.aircraft;
        FlightCondition cruise, hover;
        hover.rotors["tilt_r"].tiltDeg = 90;
        auto find = [](const std::vector<FieldMesh>& ms, const std::string& n) -> const FieldMesh& {
            for (auto& m : ms) if (m.name == n) return m;
            throw std::runtime_error(n);
        };
        auto c = aircraftMeshes(ac, &cruise), h = aircraftMeshes(ac, &hover);
        const auto &n0 = find(c, "nacelle_r"), &n1 = find(h, "nacelle_r");
        double x0 = 1e9, z1 = -1e9;
        for (auto& p : n0.points) x0 = std::min(x0, p.x);
        for (auto& p : n1.points) z1 = std::max(z1, p.z);
        QVERIFY(std::abs(x0 - 0.28) < 1e-9);               // крейсер: носок гондолы на x = 0,28
        QVERIFY2(std::abs(z1 - (0.12 + 0.17)) < 1e-6, qPrintable(QString::number(z1)));  // висение: поднялась на 0,45 − 0,28
        const auto& d1 = find(h, "rotor:tilt_r");
        double zmean = 0;
        for (auto& p : d1.points) zmean += p.z;
        zmean /= double(d1.points.size());
        QVERIFY(std::abs(zmean - (0.12 + 0.2)) < 1e-6);  // диск над осью наклона на (0,45 − 0,25)
        const auto& l1 = find(h, "nacelle_l");             // левая гондола не задана в режиме — остаётся в крейсере
        double lx = 1e9;
        for (auto& p : l1.points) lx = std::min(lx, p.x);
        QVERIFY(std::abs(lx - 0.28) < 1e-9);
    }

    void bodyShapesAndDuct() {
        Body b;
        b.shape = SectionShape::Revolution;
        b.stations = {station(0, 0.1, 0.3, 0.1, 0), station(1, 0.1, 0.3, 0.1, 0)};
        auto m = bodyMesh(b);
        for (auto& p : m.points) QVERIFY(std::abs(std::hypot(p.y, p.z - 0.2) - 0.1) < 1e-9);  // радиус = полуширина, ось на z = 0,2
        b.shape = SectionShape::Ellipse;
        m = bodyMesh(b);
        double zmax = -1e9;
        for (auto& p : m.points) zmax = std::max(zmax, p.z);
        QVERIFY(std::abs(zmax - 0.3) < 1e-9);
        Rotor r;
        r.diameter = 0.2;
        r.ducted = true;
        r.ductChord = 0.05;
        r.thrustAxisCruise = {0, 0, 1};
        r.tiltMaxDeg = 0;
        auto d = rotorDisc(r, 0);
        double rmax = 0;
        for (auto& p : d.points) rmax = std::max(rmax, std::hypot(p.x, p.y));
        QVERIFY(std::abs(rmax - 0.103) < 1e-9);  // кольцо 1,03 R
    }

    void surfaceTiltJoint() {
        LiftingSurface s;
        s.sections = {section({0, 0, 0}, 0.2, 0, "NACA 0012"), section({0, 1, 0}, 0.2, 0, "NACA 0012")};
        s.tilt = tiltJoint({0, 0, 0}, {0, 1, 0}, 0, 90, "wing_tilt");
        // Поворот по правилу правой руки вокруг +y, как у роторов (ось тяги −x → +z при 90°):
        // tilt-wing на 90° — носок вверх, задняя кромка внизу, хорда вдоль будущей тяги.
        auto m = surfaceMesh(s, 90);
        double zmin = 1e9, xmax = -1e9;
        for (auto& p : m.points) { zmin = std::min(zmin, p.z); xmax = std::max(xmax, p.x); }
        QVERIFY2(std::abs(zmin + 0.2) < 1e-6, qPrintable(QString::number(zmin)));
        QVERIFY(xmax < 0.03);
        auto m2 = surfaceMesh(s, 200);  // за пределом — ограничивается maxDeg
        for (size_t i = 0; i < m.points.size(); ++i) QVERIFY((m.points[i] - m2.points[i]).norm() < 1e-12);
    }

    void templateRoundTripV03() {
        auto m = std::make_unique<ProjectModel>(createStubEngine(), true);
        Project p = projectTemplates()[3].project;
        p.aircraft.rotors[0].ducted = true;
        p.aircraft.rotors[0].ductChord = 0.07;
        p.aircraft.rotors[0].variablePitch = true;
        p.aircraft.rotors[1].coaxialWith = "tail";
        p.aircraft.surfaces[0].tilt = tiltJoint({0.5, 0, 0.1}, {0, 1, 0}, -5, 95, "wing_tilt");
        p.cases[0].base.rotors["tilt_r"].collectiveDeg = 12.5;
        p.cases[1].sweeps.push_back(sweep(Sweep::Param::Geometry, "surfaces/wing/sections/1/chord", 0.2, 0.3, 0.05));
        m->newProject(p);
        QVERIFY(m->modified());
        QTemporaryDir d;
        QString err;
        QVERIFY(m->save(d.filePath("tr.vtol.json"), &err));
        auto m2 = std::make_unique<ProjectModel>(createStubEngine(), true);
        QVERIFY2(m2->open(d.filePath("tr.vtol.json"), &err), qPrintable(err));
        const auto& a = m2->aircraft();
        QCOMPARE(int(a.surfaces[1].role), int(SurfaceRole::VTail));
        QVERIFY(a.surfaces[0].tilt && a.surfaces[0].tilt->controlName == "wing_tilt" && a.surfaces[0].tilt->minDeg == -5);
        QCOMPARE(int(a.bodies[0].shape), int(SectionShape::Octagon));
        QCOMPARE(int(a.bodies[1].shape), int(SectionShape::Revolution));
        QCOMPARE(QString::fromStdString(a.bodies[1].tiltWithRotor), QString("tilt_r"));
        QCOMPARE(int(a.rotors[0].role), int(RotorRole::LiftAndCruise));
        QVERIFY(a.rotors[0].ducted && a.rotors[0].variablePitch && a.rotors[0].ductChord == 0.07);
        QCOMPARE(QString::fromStdString(a.rotors[1].coaxialWith), QString("tail"));
        QCOMPARE(m2->project().cases[0].base.rotors.at("tilt_r").collectiveDeg, 12.5);
        QCOMPARE(int(m2->project().cases[1].sweeps.back().param), int(Sweep::Param::Geometry));
        QCOMPARE(QString::fromStdString(m2->project().cases[1].sweeps.back().target), QString("surfaces/wing/sections/1/chord"));
        QCOMPARE(QString::fromStdString(a.configuration), QString::fromStdString(p.aircraft.configuration));
    }

    void findingsCollectedSortedDeduped() {
        auto m = openModel();
        QSignalSpy fin(m.get(), &ProjectModel::runFinished);
        m->runCase(m->project().cases.at(0));  // α до 14° — CL близко к срыву
        QVERIFY(waitFinished(fin));
        auto fs = collectFindings(*m);
        QVERIFY(!fs.empty());
        bool stall = false;
        for (auto& f : fs) stall |= f.code == "stall_margin_low" && f.where == "surface:wing";
        QVERIFY(stall);
        for (size_t i = 1; i < fs.size(); ++i) QVERIFY(fs[i - 1].severity >= fs[i].severity);
        FindingsPanel panel(m.get());
        QSignalSpy act(&panel, &FindingsPanel::elementActivated);
        panel.tree()->setCurrentItem(panel.tree()->topLevelItem(0));
        QCOMPARE(act.count(), 1);
        QCOMPARE(act.at(0).at(0).toString(), QString::fromStdString(fs[0].where));
        QCOMPARE(QString::fromStdString(meshNameFor("surface:wing")), QString("wing"));
        QCOMPARE(QString::fromStdString(meshNameFor("rotor:rear")), QString("rotor:rear"));
    }

    void viewerHighlightMatchesFields() {
        Viewer3D v;
        FieldMesh a = surfaceMesh(openModel()->aircraft().surfaces[0]);
        a.name = "wing_surface";
        FieldMesh b = a;
        b.name = "wingtip";
        v.addMesh("results", a, Qt::gray);
        v.addMesh("results", b, Qt::gray);
        v.setHighlight("wing");
        QCOMPARE(v.highlighted(), QStringList{"wing_surface"});  // «wingtip» — другой узел
        v.setHighlight({});
        QVERIFY(v.highlighted().isEmpty());
    }

#ifdef VTOL_GUI_HAVE_CORE
    // Настоящее ядро: GUI читает и пишет проект через него без потерь и без ложного «изменено».
    void coreEngineProjectRoundTrip() {
        auto m = std::make_unique<ProjectModel>(vtol::core::createEngine(), false);
        QString err;
        QVERIFY2(m->open(kProject, &err), qPrintable(err));
        QCOMPARE(int(m->aircraft().surfaces.size()), 2);
        QCOMPARE(int(m->aircraft().rotors.size()), 3);
        QVERIFY(!m->project().cases.empty());
        {
            CasePage cp(m.get());
            GeometryPage gp(m.get());
            QVERIFY(!m->modified());
        }
        QTemporaryDir d;
        QVERIFY2(m->save(d.filePath("core.vtol.json"), &err), qPrintable(err));
        auto m2 = std::make_unique<ProjectModel>(vtol::core::createEngine(), false);
        QVERIFY2(m2->open(d.filePath("core.vtol.json"), &err), qPrintable(err));
        const auto &a = m->aircraft(), &b = m2->aircraft();
        for (size_t i = 0; i < a.surfaces.size(); ++i) {
            QCOMPARE(int(a.surfaces[i].role), int(b.surfaces[i].role));
            QCOMPARE(a.surfaces[i].sections.size(), b.surfaces[i].sections.size());
            for (size_t j = 0; j < a.surfaces[i].sections.size(); ++j)
                QVERIFY((a.surfaces[i].sections[j].leadingEdge - b.surfaces[i].sections[j].leadingEdge).norm() < 1e-12);
        }
        QCOMPARE(m2->project().cases.size(), m->project().cases.size());
        // Без решателей физики расчёт завершается с понятной ошибкой, а не зависает.
        QSignalSpy fin(m.get(), &ProjectModel::runFinished);
        QVERIFY(m->runCase(m->project().cases.at(0)));
        QVERIFY(waitFinished(fin));
        QVERIFY(!m->running());
    }
#endif

    void renameRotorUpdatesReferences() {
        auto m = openModel();
        GeometryPage page(m.get());
        QVERIFY(!m->modified());
        QVERIFY(page.selectElement("rotor:rear"));
        QLineEdit* rid = nullptr;
        for (auto* e : page.findChildren<QLineEdit*>()) if (e->text() == "rear") rid = e;
        QVERIFY(rid);
        rid->setText("pusher");
        emit rid->editingFinished();
        QCOMPARE(QString::fromStdString(m->aircraft().rotors[2].id), QString("pusher"));
        QVERIFY(m->project().cases[1].base.rotors.count("pusher") == 1);
        QVERIFY(m->project().cases[1].base.rotors.count("rear") == 0);
        QVERIFY(m->modified());
    }
};

QTEST_MAIN(GuiTests)
#include "test_gui.moc"
