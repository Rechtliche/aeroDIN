// test_gui.cpp — тесты логики GUI без окна (QT_QPA_PLATFORM=offscreen).
// Проверяют числа, а не «не упало»: геометрию сеток, единицы, разбор ввода, модель проекта,
// доставку событий движка в UI-поток, отмену, отбор пустых величин результата.
#include <QDoubleSpinBox>
#include <QSpinBox>
#include <QComboBox>
#include <QRegularExpression>
#include <QFile>
#include <QElapsedTimer>
#include <QJsonDocument>
#include <QJsonObject>
#include <QSignalSpy>
#include <QTemporaryDir>
#include <QTest>
#include <QThread>
#include <cmath>
#include <atomic>
#include <map>
#include <thread>
#include <QLabel>
#include <QFileInfo>
#include <QListWidget>
#include <QTableWidget>
#include <cstring>

#include "ContractInit.h"
#include "CpuState.h"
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
#include "widgets/AnalysisPage.h"
#include "HelpTips.h"
#include "ReportExport.h"
#include <QHeaderView>
#include <QProgressBar>
#include <QPushButton>
#include <QCheckBox>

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

// ---- Эталонная «физика» для проверки отображения ----
// Движок-обёртка над заглушкой: run() отдаёт заранее посчитанный по независимой теории результат,
// через рабочий поток, как настоящее ядро. Так проверяется весь путь «физика → интерфейс»:
// поток → модель → таблица/графики/3D/замечания, без зависимости от готовности physics.
class ReferenceEngine : public IEngine {
public:
    explicit ReferenceEngine(std::map<std::string, CaseResult> canned) : base_(createStubEngine()), canned_(std::move(canned)) {}
    ~ReferenceEngine() override { for (auto& t : th_) if (t.joinable()) t.join(); }
    Project loadProject(const std::string& p) override { return base_->loadProject(p); }
    void saveProject(const Project& p, const std::string& f) override { base_->saveProject(p, f); }
    Aircraft importGeometry(const std::string& f) override { return base_->importGeometry(f); }
    std::vector<std::string> validate(const Aircraft& ac) const override { return base_->validate(ac); }
    std::vector<SolverInfo> solvers() const override { return base_->solvers(); }
    MassProperties massProperties(const Aircraft& ac, const FlightCondition& fc) const override { return base_->massProperties(ac, fc); }
    JobId run(const Aircraft& ac, const RunCase& rc, JobEvents ev) override {
        const JobId id = ++last_;
        CaseResult r = runBlocking(ac, rc);
        th_.emplace_back([id, r, ev] {
            for (const auto& p : r.points) if (ev.onPoint) ev.onPoint(id, p);
            if (ev.onProgress) ev.onProgress(id, 1.0, "готово");
            if (ev.onFinished) ev.onFinished(id, r);
        });
        return id;
    }
    void cancel(JobId) override {}
    CaseResult runBlocking(const Aircraft& ac, const RunCase& rc) override {
        auto it = canned_.find(rc.id);
        return it != canned_.end() ? it->second : base_->runBlocking(ac, rc);
    }
    void exportCsv(const CaseResult& r, const std::string& f) const override { base_->exportCsv(r, f); }
    void exportVtk(const PointResult& r, const std::string& d) const override { base_->exportVtk(r, d); }
    void exportAvl(const Aircraft& ac, const std::string& f) const override { base_->exportAvl(ac, f); }
    std::vector<DesignFinding> reviewDesign(const Aircraft&, const std::vector<CaseResult>& rs) const override {
        std::vector<DesignFinding> out;
        for (const auto& r : rs) out.insert(out.end(), r.findings.begin(), r.findings.end());
        return out;
    }

private:
    std::unique_ptr<IEngine> base_;
    std::map<std::string, CaseResult> canned_;
    std::vector<std::thread> th_;
    JobId last_ = 0;
};

constexpr double kG = 9.80665, kRho0 = 1.225, kDeg = 3.14159265358979323846 / 180;

// Крейсер tilt-tri, V = 20 м/с, по ручному расчёту docs/handcalc_tilt_tri.md: CLα 4,85 1/рад (Гельмбольд),
// αL0 −4° (NACA 4412), запас 13 % САХ, поляра CD0 + CL²/(πλe); эллиптическая нагрузка крыла (одна половина, вдоль панели).
CaseResult tiltTriCruiseReference(const Aircraft& ac) {
    CaseResult r;
    r.caseId = "cruise_20";
    r.solverId = "vlm";
    const double V = 20, q = 0.5 * kRho0 * V * V, S = ac.refArea, c = ac.refChord, b = ac.refSpan;
    const double CLa = 4.85, a0 = -4, SM = 0.13, lam = 9.46, e = 0.9;
    for (double a = -4; a <= 12 + 1e-9; a += 2) {
        PointResult p;
        p.condition.airspeed = V;
        p.condition.alphaDeg = a;
        auto& k = p.coeffs;
        k.CL = CLa * (a - a0) * kDeg;
        k.CDi = k.CL * k.CL / (3.14159265358979323846 * lam * e);
        k.CDp = 0.025;
        k.CD = k.CDi + k.CDp;
        k.Cm = 0.05 - SM * k.CL;   // Cmα = −SM·CLα относительно ЦТ
        k.filled = Coefficients::kCL | Coefficients::kCD | Coefficients::kCm | Coefficients::kCDi | Coefficients::kCDp;
        const double ar = a * kDeg;
        const Vec3 drag{std::cos(ar), 0, std::sin(ar)}, lift{-std::sin(ar), 0, std::cos(ar)};
        p.total = wrench(drag * (q * S * k.CD) + lift * (q * S * k.CL), Vec3{0, q * S * c * k.Cm, 0}, ac.refPoint);
        StabilityDerivatives d;
        d.CLa = CLa;
        d.Cma = -SM * CLa;
        d.staticMarginMac = -d.Cma / d.CLa;
        d.neutralPointX = ac.refPoint.x + SM * c;
        p.derivatives = d;
        SpanLoad sl;
        sl.surfaceId = "wing";
        const int n = 31;
        for (int i = 0; i < n; ++i) {
            const double y = 0.5 * b * i / (n - 1), eta = 2 * y / b;
            sl.y.push_back(y);
            const double ccl = 4 * S * k.CL / (3.14159265358979323846 * b) * std::sqrt(std::max(0.0, 1 - eta * eta));
            const double ch = 0.384 + (0.25 - 0.384) * eta;
            sl.chord.push_back(ch);
            sl.cl.push_back(ccl / ch);
        }
        p.spanLoads.push_back(sl);
        r.points.push_back(p);
    }
    DesignFinding f;   // по AVL: корень спиральной моды +0,099 1/с, удвоение 7,0 с < 8 с — Critical
    f.severity = DesignFinding::Severity::Critical;
    f.code = "spiral_unstable";
    f.category = "stability";
    f.text = "Спиральная мода неустойчива";
    f.where = "aircraft";
    f.value = 7.0;
    f.threshold = 8.0;
    f.unit = "с";
    r.findings.push_back(f);
    return r;
}

// Висение tilt-tri по теории импульса: тяги — по листу 17 (5,58 / 5,47 кгс), FM = 0,70, D из проекта.
CaseResult tiltTriHoverReference(const Aircraft& ac) {
    CaseResult r;
    r.caseId = "hover";
    r.solverId = "bemt";
    PointResult p;
    for (const auto& ro : ac.rotors) {
        RotorResult rr;
        rr.rotorId = ro.id;
        rr.thrust = (ro.id == "rear" ? 5.47 : 5.58) * kG;
        const double A = 3.14159265358979323846 * ro.diameter * ro.diameter / 4;
        const double Pid = std::pow(rr.thrust, 1.5) / std::sqrt(2 * kRho0 * A);
        rr.figureOfMerit = 0.70;
        rr.power = Pid / rr.figureOfMerit;
        rr.rpm = 4000;
        rr.torque = rr.power / (rr.rpm * 2 * 3.14159265358979323846 / 60);
        const double nrev = rr.rpm / 60;
        rr.CT = rr.thrust / (kRho0 * nrev * nrev * std::pow(ro.diameter, 4));
        rr.CP = rr.power / (kRho0 * nrev * nrev * nrev * std::pow(ro.diameter, 5));
        const double R = ro.diameter / 2;   // dT/dr ∝ r (идеальная крутка), ∫dT = T
        for (int i = 0; i <= 20; ++i) {
            const double x = 0.15 + 0.85 * i / 20;
            rr.rR.push_back(x);
            rr.dTdr.push_back(2 * rr.thrust * x * R / (R * R * (1 - 0.15 * 0.15)));
        }
        p.rotors.push_back(rr);
        p.condition.rotors[ro.id] = rotorState(90, rr.rpm, 0, 0, true);
    }
    p.coeffs.filled = 0;  // в висении аэродинамических коэффициентов нет
    r.points.push_back(p);
    return r;
}

double tableValue(QTableWidget* t, int row, const QString& col) {
    for (int c = 0; c < t->columnCount(); ++c)
        if (t->horizontalHeaderItem(c) && t->horizontalHeaderItem(c)->text() == col)
            return t->item(row, c) ? t->item(row, c)->text().toDouble() : qQNaN();
    return qQNaN();
}
bool hasColumn(QTableWidget* t, const QString& col) {
    for (int c = 0; c < t->columnCount(); ++c)
        if (t->horizontalHeaderItem(c) && t->horizontalHeaderItem(c)->text() == col) return true;
    return false;
}
double trapz(const QVector<QPointF>& pts) {
    double s = 0;
    for (int i = 1; i < pts.size(); ++i) s += (pts[i].x() - pts[i - 1].x()) * (pts[i].y() + pts[i - 1].y()) / 2;
    return s;
}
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
        f.name = "airfoil_cp";
        f.points = {{0.2, 0, 0}, {0.392, 0, 0.02}, {0.584, 0, 0}};   // хорда 0,384 м, носок в x = 0,2
        f.pointScalars["Cp"] = {1.0, -0.5, 0.1};
        p.fields.push_back(f);
        auto fc = AirfoilPage::pointCp(p);
        QCOMPARE(int(fc.size()), 3);
        QVERIFY(std::abs(fc[0].first) < 1e-12 && std::abs(fc[1].first - 0.5) < 1e-12 && std::abs(fc[2].first - 1) < 1e-12);
        Polyline wake;   // след без «cp» в имени не должен перебить поле Cp
        wake.name = "wake_wing";
        wake.points = {{0, 0, 0}, {5, 0, 0}};
        wake.scalar = {1, 2};
        p.lines = {wake};
        QCOMPARE(AirfoilPage::pointCp(p)[1].second, -0.5);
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
        // С решателями — настоящий расчёт cruise_20 (19 точек, status Ok); без них — понятная ошибка, а не зависание.
        bool haveVlm = false;
        for (const auto& si : m->engine().solvers()) haveVlm |= si.id == "vlm";
        QSignalSpy fin(m.get(), &ProjectModel::runFinished);
        QElapsedTimer tt;
        tt.start();
        QVERIFY(m->runCase(m->project().cases.at(0)));
        QVERIFY(waitFinished(fin, 120000));
        qInfo("cruise_20 через окно: %lld мс", tt.elapsed());
        QVERIFY(!m->running());
        const auto& r = m->results().back();
        if (haveVlm) {
            QCOMPARE(int(r.status), int(Status::Ok));
            QCOMPARE(int(r.points.size()), 19);
        } else {
            QVERIFY(r.status != Status::Ok);
        }
    }

    // Шаблоны «Новый проект» считаются настоящей физикой: проверка геометрии проходит, все кейсы — status Ok.
    void templatesRunWithRealPhysics() {
        auto eng = vtol::core::createEngine();
        bool have = false;
        for (const auto& si : eng->solvers()) have |= si.id == "vlm";
        if (!have) QSKIP("решатели физики не зарегистрированы");
        const auto ts = projectTemplates();
        for (size_t i = 1; i < ts.size(); ++i) {
            const auto& p = ts[i].project;
            auto problems = eng->validate(p.aircraft);
            QVERIFY2(problems.empty(), qPrintable(ts[i].title + ": " + (problems.empty() ? QString() : QString::fromStdString(problems.front()))));
            for (RunCase c : p.cases) {
                // Серия сокращается до двух первых точек (знак шага и направление сохраняются): тест проверяет,
                // что ядро принимает кейс и решатель считает, а не время полного прогона (оно за физикой).
                for (auto& sw : c.sweeps)
                    if (std::abs(sw.to - sw.from) > std::abs(sw.step)) sw.to = sw.from + sw.step;
                clearUpperVectorState();   // runBlocking считает в этом потоке — см. CpuState.h
                QElapsedTimer ct;
                ct.start();
                auto r = eng->runBlocking(p.aircraft, c);
                qInfo("%s / %s (%s): %d точек, %lld мс", qPrintable(ts[i].title), c.id.c_str(), c.solverId.c_str(), int(r.points.size()), ct.elapsed());
                QString msg;
                for (const auto& m : r.messages) if (m.level == Message::Level::Error) msg += QString::fromStdString(m.text) + "; ";
                QVERIFY2(r.status == Status::Ok && !r.points.empty(), qPrintable(ts[i].title + " / " + QString::fromStdString(c.id) + ": " + msg));
            }
        }
    }

    // Серия «наклон 90 → 0»: в форме шаг по модулю, в проект уходит со знаком (ядро отвергает 90→0 с шагом +10).
    void sweepStepSignFollowsDirection() {
        auto m = std::make_unique<ProjectModel>(createStubEngine(), true);
        const auto ts = projectTemplates();
        m->newProject(ts[3].project);   // tilt-rotor: hover, transition (90 → 0), cruise
        CasePage page(m.get());
        auto* list = page.findChild<QListWidget*>();
        QVERIFY(list);
        list->setCurrentRow(1);
        QCoreApplication::processEvents();
        QCOMPARE(QString::fromStdString(m->project().cases[1].id), QString("transition"));
        QDoubleSpinBox* step = nullptr;
        for (QDoubleSpinBox* sp : page.findChildren<QDoubleSpinBox*>())
            if (sp->maximum() >= 1e6 && sp->isEnabled() && std::abs(sp->value() - 10) < 1e-9) step = sp;
        QVERIFY2(step, "в форме шаг должен показываться по модулю (10)");
        step->setValue(5);
        const auto& sw = m->project().cases[1].sweeps.at(0);
        QCOMPARE(sw.from, 90.0);
        QCOMPARE(sw.to, 0.0);
        QCOMPARE(sw.step, -5.0);
    }

    // Регрессия: после текстовых виджетов Qt потоки расчёта не должны наследовать «грязные» старшие
    // половины YMM (штраф SSE↔AVX, расчёт в 5 раз медленнее). Проверка по XGETBV(1), без замеров времени.
    void workerThreadsStartWithCleanVectorState() {
        if (!canInspectVectorState()) QSKIP("XGETBV(1) не поддерживается — проверить состояние нельзя");
        { QLineEdit e; QDoubleSpinBox s; e.setText("1.5"); s.setValue(2.5); }   // то, что «пачкает» состояние
        clearUpperVectorState();
        bool dirtyInWorker = true;
        std::thread([&] { dirtyInWorker = upperVectorStateDirty(); }).join();
        QVERIFY(!dirtyInWorker);
        // И через модель: поток, который создаёт IEngine::run, стартует чистым.
        auto ref = std::map<std::string, CaseResult>{};
        struct Probe : public ReferenceEngine {
            using ReferenceEngine::ReferenceEngine;
            std::atomic<int> dirty{-1};
            JobId run(const Aircraft& ac, const RunCase& rc, JobEvents ev) override {
                std::thread([this] { dirty = upperVectorStateDirty() ? 1 : 0; }).join();
                return ReferenceEngine::run(ac, rc, std::move(ev));
            }
        };
        auto eng = std::make_unique<Probe>(ref);
        Probe* probe = eng.get();
        auto m = std::make_unique<ProjectModel>(std::move(eng), false);
        QString err;
        QVERIFY(m->open(kProject, &err));
        { QLineEdit e; e.setText("снова"); }
        QSignalSpy fin(m.get(), &ProjectModel::runFinished);
        QVERIFY(m->runCase(m->project().cases.at(0)));
        QVERIFY(waitFinished(fin));
        QCOMPARE(probe->dirty.load(), 0);
    }

    // Настоящая физика через интерфейс (если решатели зарегистрированы): то, что видит пользователь
    // в таблице и на графиках, сверяется с ручным расчётом (docs/handcalc_tilt_tri.md) и с самосогласованием
    // (эпюра по размаху ↔ CL, тяга по радиусу ↔ T), а не только «не упало».
    void realPhysicsCruiseDisplayed() {
        auto m = std::make_unique<ProjectModel>(vtol::core::createEngine(), false);
        QString err;
        QVERIFY2(m->open(kProject, &err), qPrintable(err));
        bool haveVlm = false;
        for (const auto& si : m->engine().solvers()) haveVlm |= si.id == "vlm";
        if (!haveVlm) QSKIP("решатель vlm не зарегистрирован");
        ResultsPage page(m.get());
        QSignalSpy fin(m.get(), &ProjectModel::runFinished);
        QVERIFY(m->runCase(m->project().cases.at(0)));
        QVERIFY(waitFinished(fin, 120000));
        QCoreApplication::processEvents();
        const CaseResult& r = m->results().back();
        QCOMPARE(QString::fromStdString(r.caseId), QString("cruise_20"));
        auto* t = page.findChild<QTableWidget*>();
        QCOMPARE(t->rowCount(), int(r.points.size()));
        QVERIFY(r.points.size() >= 10);
        int i0 = -1;   // точка α = 4°
        for (int i = 0; i < int(r.points.size()); ++i) if (std::abs(r.points[size_t(i)].condition.alphaDeg - 4) < 1e-9) i0 = i;
        QVERIFY(i0 >= 0);
        const auto& p = r.points[size_t(i0)];
        QVERIFY(p.coeffs.has(Coefficients::kCL));
        QVERIFY(std::abs(tableValue(t, i0, "CL") - p.coeffs.CL) < 1e-4 * std::max(1.0, std::abs(p.coeffs.CL)));
        // CLα по таблице (две соседние точки) — порядок Гельмбольда для крыла + оперения (4,85…6 1/рад).
        const double CLa = (tableValue(t, i0 + 1, "CL") - tableValue(t, i0 - 1, "CL")) / (2 * kDeg);
        qInfo("CLα по таблице: %.3f 1/рад", CLa);
        QVERIFY2(CLa > 4.5 && CLa < 6.5, qPrintable(QString::number(CLa)));
        // Фокус и запас, как их показывает таблица.
        if (hasColumn(t, "x НФ, м")) {
            const double xnp = tableValue(t, i0, "x НФ, м"), sm = tableValue(t, i0, "запас устойчивости, % САХ");
            qInfo("x НФ %.4f м, запас %.2f %% САХ", xnp, sm);
            QVERIFY2(xnp > 0.815 && xnp < 0.875, qPrintable(QString::number(xnp)));     // ручной 0,835–0,849 ± допуск методики
            const double smFromXnp = (xnp - m->aircraft().refPoint.x) / m->aircraft().refChord * 100;
            QVERIFY2(std::abs(sm - smFromXnp) < 0.5, qPrintable(QString("%1 vs %2").arg(sm).arg(smFromXnp)));  // согласованность
        }
        // Подъёмная сила вверх в осях геометрии.
        if (p.coeffs.CL > 0) QVERIFY(tableValue(t, i0, "Fz, Н") > 0);
        // Эпюра по размаху: Σ по всем поверхностям ∫c·cl ds (обе половины) ≈ CL·S с учётом наклона V-оперения.
        page.setPlotMode(1);
        QComboBox* ysel = nullptr;
        for (QComboBox* c : page.findChildren<QComboBox*>()) if (c->findText("c·cl, м") >= 0) ysel = c;
        QVERIFY(ysel);
        auto* ps = page.findChild<QSpinBox*>();
        QVERIFY(ps);
        ps->setValue(i0 + 1);
        ysel->setCurrentText("c·cl, м");
        QCoreApplication::processEvents();
        double liftWing = 0;
        QStringList names;
        for (const auto& s : page.plot()->series()) {
            names << s.name;
            auto pts = s.pts;
            std::sort(pts.begin(), pts.end(), [](const QPointF& a, const QPointF& b) { return a.x() < b.x(); });
            if (s.name.startsWith("wing")) liftWing += std::abs(trapz(pts));
        }
        qInfo("серии по размаху: %s", qPrintable(names.join(", ")));
        QVERIFY(names.contains("wing") && !names.contains("wing:left"));   // половины склеены в одну серию
        const double CLwing = liftWing / m->aircraft().refArea;
        qInfo("CL крыла по эпюре %.4f, CL аппарата %.4f", CLwing, p.coeffs.CL);
        QVERIFY2(CLwing > 0.7 * p.coeffs.CL && CLwing < 1.15 * p.coeffs.CL, qPrintable(QString("%1 vs %2").arg(CLwing).arg(p.coeffs.CL)));
        // Замечания физики видны в панели.
        FindingsPanel fp(m.get());
        fp.refresh();
        QStringList codes;
        for (const auto& f : m->engine().reviewDesign(m->aircraft(), m->results())) codes << QString::fromStdString(f.code);
        qInfo("findings: %s", qPrintable(codes.join(", ")));
        QCOMPARE(fp.tree()->topLevelItemCount() > 0, !codes.isEmpty());
    }

    void realPhysicsHoverDisplayed() {
        auto m = std::make_unique<ProjectModel>(vtol::core::createEngine(), false);
        QString err;
        QVERIFY2(m->open(kProject, &err), qPrintable(err));
        bool have = false;
        for (const auto& si : m->engine().solvers()) have |= si.id == "bemt";
        if (!have) QSKIP("решатель bemt не зарегистрирован");
        ResultsPage page(m.get());
        QSignalSpy fin(m.get(), &ProjectModel::runFinished);
        int hi = -1;
        for (int i = 0; i < int(m->project().cases.size()); ++i) if (m->project().cases[size_t(i)].id == "hover") hi = i;
        QVERIFY(hi >= 0);
        QVERIFY(m->runCase(m->project().cases[size_t(hi)]));
        QVERIFY(waitFinished(fin, 120000));
        QCoreApplication::processEvents();
        const auto& r = m->results().back();
        QVERIFY(!r.points.empty());
        const auto& p = r.points[0];
        auto* t = page.findChild<QTableWidget*>();
        double Tsum = 0, Psum = 0;
        for (const auto& rr : p.rotors) {
            const QString id = QString::fromStdString(rr.rotorId);
            const double T = tableValue(t, 0, "T " + id + ", Н"), P = tableValue(t, 0, "P " + id + ", Вт");
            const double FM = tableValue(t, 0, "FM " + id);
            qInfo("%s: T %.2f Н, P %.1f Вт, FM %.3f, n %.0f об/мин", qPrintable(id), T, P, FM, rr.rpm);
            QVERIFY(std::abs(T - rr.thrust) < 1e-3 * std::max(1.0, rr.thrust));
            // FM по определению контракта из показанных T и P.
            const auto* ro = &m->aircraft().rotors[0];
            for (const auto& x : m->aircraft().rotors) if (x.id == rr.rotorId) ro = &x;
            const double A = 3.14159265358979323846 * ro->diameter * ro->diameter / 4;
            const double rho = p.condition.atm.rho > 0 ? p.condition.atm.rho : kRho0;
            const double FMdef = std::pow(T, 1.5) / (std::sqrt(2 * rho * A) * P);
            QVERIFY2(std::abs(FM - FMdef) < 0.01, qPrintable(QString("%1 vs %2").arg(FM).arg(FMdef)));
            QVERIFY2(FM > 0.4 && FM < 0.85, qPrintable(QString::number(FM)));
            Tsum += T;
            Psum += P;
        }
        qInfo("ΣT %.1f Н (вес 163,6 Н), ΣP %.0f Вт (лист 17: 2600 Вт электр.)", Tsum, Psum);
        QVERIFY(std::abs(Tsum - 16.63 * kG) < 0.03 * Tsum);   // тяги заданы в кейсе
        page.setPlotMode(2);
        QCOMPARE(page.plot()->series().size(), int(p.rotors.size()));
        if (!p.rotors[0].rR.empty()) {
            const double R = m->aircraft().rotors[0].diameter / 2;
            const double Tint = trapz(page.plot()->series()[0].pts) * R;
            qInfo("∫dT/dr по графику %.2f Н, T %.2f Н", Tint, p.rotors[0].thrust);
            QVERIFY2(std::abs(Tint - p.rotors[0].thrust) < 0.1 * p.rotors[0].thrust, "dT/dr по графику не даёт тягу (единицы оси?)");
        }
    }

    void realPhysicsNoiseDisplayed() {
        auto m = std::make_unique<ProjectModel>(vtol::core::createEngine(), false);
        QString err;
        QVERIFY2(m->open(kProject, &err), qPrintable(err));
        bool have = false;
        for (const auto& si : m->engine().solvers()) have |= si.id == "noise";
        if (!have) QSKIP("решатель noise не зарегистрирован");
        ResultsPage page(m.get());
        FieldsPage fields(m.get());
        QSignalSpy fin(m.get(), &ProjectModel::runFinished);
        RunCase rc;
        for (const auto& c : m->project().cases) if (c.id == "hover") rc = c;
        QVERIFY(rc.id == "hover");
        rc.id = "hover_noise";
        rc.solverId = "noise";
        rc.sweeps.clear();
        rc.options = {{"distance", "10"}, {"groundN", "11"}};
        QVERIFY(m->runCase(rc));
        QVERIFY(waitFinished(fin, 120000));
        QCoreApplication::processEvents();
        const auto& r = m->results().back();
        QCOMPARE(int(r.points.size()), 1);
        const auto& p = r.points[0];
        QCOMPARE(int(p.status), int(Status::Ok));
        auto* t = page.findChild<QTableWidget*>();
        const double dBA = tableValue(t, 0, "noise_dBA");
        qInfo("noise через GUI: %.1f дБА, OASPL %.1f дБ на 10 м под аппаратом", dBA, p.scalars.at("noise_OASPL_dB"));
        QVERIFY(std::abs(dBA - p.scalars.at("noise_dBA")) < 0.01);
        QVERIFY(dBA > 60 && dBA < 90);
        // спектр: первая линия тонов — на BPF первого ротора
        const auto& ps = page.plot()->series();
        QVERIFY(page.plot()->logX());
        QVERIFY(!ps.isEmpty() && ps[0].stems);
        double bpfMin = 1e9;
        for (const auto& [n, v] : p.scalars) if (n.rfind("BPF_", 0) == 0) bpfMin = std::min(bpfMin, v);
        double fMin = 1e9;
        for (const auto& q : ps[0].pts) fMin = std::min(fMin, q.x());
        QVERIFY2(std::abs(fMin - bpfMin) < 1e-6, qPrintable(QString("%1 vs %2").arg(fMin).arg(bpfMin)));
        fields.showPoint(int(m->results().size()) - 1, 0);
        const QStringList names = fields.viewer()->layerNames();
        QVERIFY(names.contains("noise_ground") && names.contains("noise_directivity"));
        QVERIFY(!names.contains("noise_spectrum") && !names.contains("noise_spectrum_broadband"));
    }
#endif


    // ===== Отображение результатов физики (эталонные данные, tilt-tri) =====

    // Площадь, САХ и удлинение, которые показывает «Геометрия», против ручного расчёта и независимого интегрирования.
    void geometryInfoMatchesHandcalc() {
        auto m = openModel();
        GeometryPage page(m.get());
        auto info = [&](const char* where) {
            page.selectElement(where);
            for (auto* l : page.findChildren<QLabel*>())
                if (l->text().startsWith("Площадь")) return l->text();
            return QString();
        };
        auto nums = [](const QString& t) {
            QList<double> v;
            QRegularExpression re("(\\d+\\.\\d+)");
            for (auto it = re.globalMatch(t); it.hasNext();) v << it.next().captured(1).toDouble();
            return v;   // S, размах, САХ, λ
        };
        const auto w = nums(info("surface:wing"));
        QCOMPARE(w.size(), 4);
        QVERIFY2(std::abs(w[0] - 0.9510) < 5e-4, qPrintable(QString::number(w[0])));   // handcalc: 0,9510 м²
        QVERIFY(std::abs(w[2] - 0.3217) < 5e-4);                                         // САХ 0,3217 м
        QVERIFY(std::abs(w[3] - 9.46) < 0.01);                                           // λ 9,46
        // Любая поверхность: численное интегрирование c(s) и c²(s) по длине панели.
        for (const auto& sf : m->aircraft().surfaces) {
            double S = 0, I2 = 0, L = 0;
            for (size_t i = 0; i + 1 < sf.sections.size(); ++i) {
                const auto &a = sf.sections[i], &b = sf.sections[i + 1];
                const double len = std::hypot(b.leadingEdge.y - a.leadingEdge.y, b.leadingEdge.z - a.leadingEdge.z);
                for (int k = 0; k < 2000; ++k) {
                    const double t = (k + 0.5) / 2000, ch = a.chord + (b.chord - a.chord) * t;
                    S += ch * len / 2000;
                    I2 += ch * ch * len / 2000;
                }
                L += len;
            }
            const double kk = sf.mirrorY ? 2 : 1;
            const auto v = nums(info(("surface:" + sf.id).c_str()));
            QCOMPARE(v.size(), 4);
            QVERIFY2(std::abs(v[0] - kk * S) < 5e-4, qPrintable(QString::fromStdString(sf.id)));
            QVERIFY(std::abs(v[2] - I2 / S) < 5e-4);
            QVERIFY(std::abs(v[3] - (kk * L) * (kk * L) / (kk * S)) < 0.01);
        }
    }

    // Крейсер: числа таблицы = числа физики; знаки сил в осях геометрии; эпюра по размаху даёт CL; запас в % САХ.
    void cruiseReferenceDisplayed() {
        Project pr = createStubEngine()->loadProject(kProject.toStdString());
        const CaseResult ref = tiltTriCruiseReference(pr.aircraft);
        auto m = std::make_unique<ProjectModel>(std::make_unique<ReferenceEngine>(std::map<std::string, CaseResult>{{"cruise_20", ref}}), false);
        QString err;
        QVERIFY(m->open(kProject, &err));
        ResultsPage page(m.get());
        QSignalSpy fin(m.get(), &ProjectModel::runFinished);
        QVERIFY(m->runCase(m->project().cases.at(0)));
        QVERIFY(waitFinished(fin));
        QCoreApplication::processEvents();
        auto* t = page.findChild<QTableWidget*>();
        QVERIFY(t);
        QCOMPARE(t->rowCount(), int(ref.points.size()));
        for (int i = 0; i < t->rowCount(); ++i) {
            const auto& p = ref.points[size_t(i)];
            const auto rel = [](double a, double b) { return std::abs(a - b) <= 1e-4 * std::max(1.0, std::abs(b)); };
            QVERIFY(rel(tableValue(t, i, "α, °"), p.condition.alphaDeg));
            QVERIFY(rel(tableValue(t, i, "CL"), p.coeffs.CL));
            QVERIFY(rel(tableValue(t, i, "CD"), p.coeffs.CD));
            QVERIFY(rel(tableValue(t, i, "Cm (тангаж)"), p.coeffs.Cm));
            QVERIFY(rel(tableValue(t, i, "K = CL/CD"), p.coeffs.CL / p.coeffs.CD));
            QVERIFY(rel(tableValue(t, i, "Fz, Н"), p.total.force.z));
            QVERIFY(rel(tableValue(t, i, "запас устойчивости, % САХ"), 13.0));
            // Подъёмная сила вверх (+z), сопротивление назад (+x) — оси геометрии.
            if (p.coeffs.CL > 0) QVERIFY(tableValue(t, i, "Fz, Н") > 0);
            if (std::abs(p.condition.alphaDeg) < 1e-9) QVERIFY(tableValue(t, i, "Fx, Н") > 0);
        }
        {   // Fz = q·S·(CL·cos α + CD·sin α): величина считается из коэффициентов, а не только копируется
            const auto& p4 = ref.points[4];
            const double ar = p4.condition.alphaDeg * kDeg, qS = 0.5 * kRho0 * 400 * pr.aircraft.refArea;
            QVERIFY(std::abs(tableValue(t, 4, "Fz, Н") - qS * (p4.coeffs.CL * std::cos(ar) + p4.coeffs.CD * std::sin(ar))) < 0.01);
        }
        QVERIFY(hasColumn(t, "CDi") && hasColumn(t, "CDp"));
        QVERIFY(!hasColumn(t, "CY") && !hasColumn(t, "Cl (крен)") && !hasColumn(t, "Cn (рыскание)"));  // не считались
        // Эпюра c·cl вдоль панели: 2∫c·cl dy / S = CL (одна половина, зеркальное крыло).
        page.setPlotMode(1);
        QComboBox* ysel = nullptr;
        for (QComboBox* c : page.findChildren<QComboBox*>()) if (c->findText("c·cl, м") >= 0) ysel = c;
        QVERIFY(ysel);
        ysel->setCurrentText("c·cl, м");
        QCoreApplication::processEvents();
        QCOMPARE(page.plot()->series().size(), 1);
        const double CLspan = 2 * trapz(page.plot()->series()[0].pts) / pr.aircraft.refArea;
        const double CLref = ref.points[0].coeffs.CL;   // показана точка 1
        QVERIFY2(std::abs(CLspan - CLref) < 0.01 * std::abs(CLref) + 1e-3, qPrintable(QString("%1 vs %2").arg(CLspan).arg(CLref)));
        // Замечание физики попадает в панель первым и критическим.
        FindingsPanel fp(m.get());
        fp.refresh();
        QVERIFY(fp.tree()->topLevelItemCount() >= 1);
        auto* top = fp.tree()->topLevelItem(0);
        QVERIFY(top->text(0).contains("критич"));
        QVERIFY(top->text(2).contains("Спиральная"));
        QVERIFY(top->text(3).contains("7") && top->text(3).contains("8"));
    }

    // Висение: T, P, FM, CT, CP винтов показываются как посчитаны; сумма мощностей ≈ ручной расчёт;
    // ∫dT/dr dr по графику = T; диски в 3D горизонтальны.
    void hoverReferenceDisplayed() {
        Project pr = createStubEngine()->loadProject(kProject.toStdString());
        const CaseResult ref = tiltTriHoverReference(pr.aircraft);
        auto m = std::make_unique<ProjectModel>(std::make_unique<ReferenceEngine>(std::map<std::string, CaseResult>{{"hover", ref}}), false);
        QString err;
        QVERIFY(m->open(kProject, &err));
        ResultsPage page(m.get());
        QSignalSpy fin(m.get(), &ProjectModel::runFinished);
        int hi = -1;
        for (int i = 0; i < int(m->project().cases.size()); ++i) if (m->project().cases[size_t(i)].id == "hover") hi = i;
        QVERIFY(hi >= 0);
        QVERIFY(m->runCase(m->project().cases[size_t(hi)]));
        QVERIFY(waitFinished(fin));
        QCoreApplication::processEvents();
        auto* t = page.findChild<QTableWidget*>();
        double Pid = 0;
        for (const auto& rr : ref.points[0].rotors) {
            const QString id = QString::fromStdString(rr.rotorId);
            QVERIFY(std::abs(tableValue(t, 0, "T " + id + ", Н") - rr.thrust) < 1e-3);
            QVERIFY(std::abs(tableValue(t, 0, "P " + id + ", Вт") - rr.power) < 1e-2);
            QVERIFY(std::abs(tableValue(t, 0, "FM " + id) - 0.70) < 1e-6);
            QVERIFY2(hasColumn(t, "CT " + id) && hasColumn(t, "CP " + id), "CT/CP винта не показаны");
            QVERIFY(std::abs(tableValue(t, 0, "CT " + id) - rr.CT) < 1e-4 * rr.CT);
            Pid += rr.power * rr.figureOfMerit;
        }
        QVERIFY2(std::abs(Pid - 1551) < 0.02 * 1551, qPrintable(QString::number(Pid)));  // handcalc: 1551 Вт
        QVERIFY(!hasColumn(t, "CL"));   // в висении коэффициенты не считались — не показываем нули
        page.setPlotMode(2);
        QCOMPARE(page.plot()->series().size(), 3);
        const double R = pr.aircraft.rotors[0].diameter / 2;
        const double T = trapz(page.plot()->series()[0].pts) * R;   // ось X — r/R
        QVERIFY2(std::abs(T - ref.points[0].rotors[0].thrust) < 0.005 * T, qPrintable(QString::number(T)));
        // 3D: при наклоне 90° ось тяги каждого винта — +z (диск горизонтален).
        for (const auto& ro : pr.aircraft.rotors) {
            Vec3 hub, ax;
            rotorPose(ro, 90, hub, ax);
            QVERIFY2(std::abs(ax.z - 1) < 1e-6, ro.id.c_str());
            rotorPose(ro, 0, hub, ax);
            QVERIFY(std::abs(ax.x + 1) < 1e-6);   // в крейсере тянут вперёд (−x)
        }
    }

    // Поля и линии в формате physics: ячейковый dCp выбирается сам, следы — один слой, подсветка узла поверх поля.
    void fieldsPagePhysicsFormat() {
        Project pr = createStubEngine()->loadProject(kProject.toStdString());
        CaseResult r;
        r.caseId = "cruise_20";
        r.solverId = "vlm";
        PointResult p;
        p.condition.airspeed = 20;
        FieldMesh f;
        f.name = "lifting_surfaces";
        f.points = {{0.7, 0, 0.17}, {1.1, 0, 0.17}, {1.1, 1.5, 0.17}, {0.7, 1.5, 0.17}};
        f.cells = {{0, 1, 2, 3}};
        f.cellScalars["dCp"] = {0.8};
        f.cellScalars["Gamma"] = {1.2};
        p.fields.push_back(f);
        for (int i = 0; i < 3; ++i) {
            Polyline w;
            w.name = "wake_wing";
            w.points = {{0.8, 0.5 * i, 0.17}, {5, 0.5 * i, 0.17}};
            p.lines.push_back(w);
        }
        r.points.push_back(p);
        auto m = std::make_unique<ProjectModel>(std::make_unique<ReferenceEngine>(std::map<std::string, CaseResult>{{"cruise_20", r}}), false);
        QString err;
        QVERIFY(m->open(kProject, &err));
        FieldsPage page(m.get());
        QSignalSpy fin(m.get(), &ProjectModel::runFinished);
        QVERIFY(m->runCase(m->project().cases.at(0)));
        QVERIFY(waitFinished(fin));
        QCoreApplication::processEvents();
        page.showPoint(int(m->results().size()) - 1, 0);
        QStringList names = page.viewer()->layerNames();
        QCOMPARE(names.count("wake_wing"), 1);
        QVERIFY(names.contains("lifting_surfaces"));
        QComboBox* field = nullptr;
        for (QComboBox* c : page.findChildren<QComboBox*>()) if (c->findText("dCp (яч.)") >= 0) field = c;
        QVERIFY(field);
        QCOMPARE(field->currentText(), QString("dCp (яч.)"));   // а не «(нет)»
        page.highlightElement("wing");
        QVERIFY(page.viewer()->highlighted().contains("wing"));   // узел виден, хотя модель скрыта полями
        page.highlightElement("");
        QVERIFY(page.viewer()->highlighted().isEmpty());
        QCOMPARE(formatValue(-2.6782e-17), QString("0"));
        QCOMPARE(formatValue(0.47028), QString("0.47028"));
        QCOMPARE(formatValue(-6.2336e-15), QString("0"));
    }

    // ===== Шум винтов (решатель noise) и коэффициенты планера (airframe_*) — формат physics =====
    void noiseResultDisplayed() {
        CaseResult r;
        r.caseId = "cruise_20";
        r.solverId = "noise";
        PointResult p;
        Polyline tones, bb, dir;
        tones.name = "noise_spectrum";
        for (int m = 1; m <= 3; ++m) {
            tones.points.push_back({155.6 * m, 0, 70.0 - 8 * m});
            tones.scalar.push_back(70.0 - 8 * m);
        }
        tones.points.push_back({155.6 * 4, 0, -50});   // у оси винта: ниже порога слышимости — не показывается
        tones.scalar.push_back(-50);
        bb.name = "noise_spectrum_broadband";
        for (double f : {500.0, 630.0, 800.0, 1000.0, 1250.0}) {
            bb.points.push_back({f, 0, 60});
            bb.scalar.push_back(60);
        }
        dir.name = "noise_directivity";
        for (int k = 0; k < 3; ++k) {
            dir.points.push_back({-10.0 * std::sin(k * 90 * kDeg), 0, -10.0 * std::cos(k * 90 * kDeg)});
            dir.scalar.push_back(70 + k);
        }
        p.lines = {tones, bb, dir};
        FieldMesh g;
        g.name = "noise_ground";
        g.points = {{-30, -30, -10}, {30, -30, -10}, {30, 30, -10}, {-30, 30, -10}};
        g.cells = {{0, 1, 2, 3}};
        g.pointScalars["OASPL_dB"] = {60, 61, 62, 63};
        g.pointScalars["dBA"] = {59, 60, 61, 62};
        p.fields.push_back(g);
        p.scalars = {{"noise_OASPL_dB", 72.5}, {"noise_dBA", 71.25}, {"noise_distance_m", 10},
                     {"noise_OASPL_dB_phi180", 72}, {"noise_OASPL_dB_phi0", 70}, {"noise_OASPL_dB_phi90", 71}};
        r.points.push_back(p);
        auto m = std::make_unique<ProjectModel>(std::make_unique<ReferenceEngine>(std::map<std::string, CaseResult>{{"cruise_20", r}}), false);
        QString err;
        QVERIFY(m->open(kProject, &err));
        ResultsPage page(m.get());
        FieldsPage fields(m.get());
        QSignalSpy fin(m.get(), &ProjectModel::runFinished);
        QVERIFY(m->runCase(m->project().cases.at(0)));
        QVERIFY(waitFinished(fin));
        QCoreApplication::processEvents();
        // одна точка шума — сразу спектр: тоны «палками», полосы линией, ось частот логарифмическая
        auto* mode = page.findChildren<QComboBox*>().front();
        QCOMPARE(mode->currentIndex(), 3);
        const auto& ps = page.plot()->series();
        QCOMPARE(int(ps.size()), 2);
        QVERIFY(ps[0].stems && !ps[0].lines);
        QVERIFY(ps[1].lines && !ps[1].stems);
        QCOMPARE(ps[0].pts[0], QPointF(155.6, 62));
        QCOMPARE(int(ps[0].pts.size()), 3);
        QCOMPARE(int(ps[1].pts.size()), 5);
        QVERIFY(page.plot()->logX());
        auto* t = page.findChild<QTableWidget*>();
        QCOMPARE(tableValue(t, 0, "noise_dBA"), 71.25);
        // направленность: по углу, по возрастанию
        page.setPlotMode(4);
        QVERIFY(!page.plot()->logX());
        QCOMPARE(int(page.plot()->series().size()), 1);
        const auto& d = page.plot()->series()[0].pts;
        QCOMPARE(int(d.size()), 3);
        QCOMPARE(d[0], QPointF(0, 70));
        QCOMPARE(d[2], QPointF(180, 72));
        page.setPlotMode(0);
        QVERIFY(!page.plot()->logX());
        // 3D: спектры — не геометрия; карта на земле и диаграмма — да; по умолчанию дБА
        fields.showPoint(int(m->results().size()) - 1, 0);
        const QStringList names = fields.viewer()->layerNames();
        QVERIFY(names.contains("noise_ground"));
        QVERIFY(names.contains("noise_directivity"));
        QVERIFY(!names.contains("noise_spectrum"));
        QVERIFY(!names.contains("noise_spectrum_broadband"));
        QComboBox* field = nullptr;
        for (QComboBox* c : fields.findChildren<QComboBox*>()) if (c->findText("dBA") >= 0) field = c;
        QVERIFY(field);
        QCOMPARE(field->currentText(), QString("dBA"));
        QComboBox* cmap = nullptr;
        for (QComboBox* c : fields.findChildren<QComboBox*>()) if (c->findText("Последовательная") >= 0) cmap = c;
        QVERIFY(cmap);
        QCOMPARE(cmap->currentIndex(), 1);   // уровни шума — последовательная шкала
    }

    void flutterPlotsDisplayed() {
        CaseResult r;
        r.caseId = "cruise_20";
        r.solverId = "flutter";
        PointResult p;
        for (int k = 1; k <= 2; ++k) {
            Polyline z, f;
            z.name = "flutter_zeta:wing:2pi:" + std::to_string(k);
            f.name = "flutter_freq:wing:2pi:" + std::to_string(k);
            for (double V = 10; V <= 60 + 1e-9; V += 10) {
                z.points.push_back({V, k == 1 ? 0.05 - 0.002 * V : 0.03, 0});   // форма 1: ζ = 0 при 25 м/с
                f.points.push_back({V, 8.0 * k + 0.01 * V, 0});
            }
            p.lines.push_back(z);
            p.lines.push_back(f);
        }
        Polyline beam;
        beam.name = "struct_mode1:wing";
        beam.points = {{0.8, 0, 0.17}, {0.8, 1.5, 0.2}};
        beam.scalar = {0, 1};
        p.lines.push_back(beam);
        p.scalars = {{"flutter_V_TAS", 25}, {"flutter_V_EAS", 24.6}, {"flutter_VD_EAS", 35}};
        r.points.push_back(p);
        auto m = std::make_unique<ProjectModel>(std::make_unique<ReferenceEngine>(std::map<std::string, CaseResult>{{"cruise_20", r}}), false);
        QString err;
        QVERIFY(m->open(kProject, &err));
        ResultsPage page(m.get());
        FieldsPage fields(m.get());
        QSignalSpy fin(m.get(), &ProjectModel::runFinished);
        QVERIFY(m->runCase(m->project().cases.at(0)));
        QVERIFY(waitFinished(fin));
        QCoreApplication::processEvents();
        auto* mode = page.findChildren<QComboBox*>().front();
        QCOMPARE(mode->currentIndex(), 5);   // одна точка флаттера — сразу V–g
        const auto& g = page.plot()->series();
        QCOMPARE(int(g.size()), 2);
        QCOMPARE(g[0].name, QString("wing:2pi:1"));
        QCOMPARE(int(g[0].pts.size()), 6);
        QCOMPARE(g[0].pts[1], QPointF(20, 0.01));
        page.setPlotMode(6);
        const auto& fq = page.plot()->series();
        QCOMPARE(int(fq.size()), 2);
        QCOMPARE(fq[1].pts[0], QPointF(10, 16.1));
        fields.showPoint(int(m->results().size()) - 1, 0);
        const QStringList names = fields.viewer()->layerNames();
        QVERIFY(names.contains("struct_mode1:wing"));   // форма балки — геометрия
        for (const auto& n : names) QVERIFY2(!n.startsWith("flutter_"), qPrintable(n));
    }

    void airframeCoefficientsLabelled() {
        PointResult p;
        p.coeffs.CL = 0.9;
        p.coeffs.CD = -0.12;   // в переходе: тяга винтов больше сопротивления
        p.coeffs.filled = Coefficients::kCL | Coefficients::kCD;
        p.scalars = {{"airframe_CL", 0.6}, {"airframe_CD", 0.05}, {"airframe_Cm", -0.01}, {"power_total_W", 900}};
        std::map<QString, double> v;
        for (const auto& [n, x] : pointVariables(p)) v[n] = x;
        QCOMPARE(v.count("CL (с винтами)"), size_t(1));
        QCOMPARE(v.count("CD (с винтами)"), size_t(1));
        QCOMPARE(v.count("CL"), size_t(0));
        QCOMPARE(v["CD планера"], 0.05);
        QCOMPARE(v["Cm (тангаж) планера"], -0.01);
        QCOMPARE(v["K планера = CL/CD"], 12.0);
        QCOMPARE(v.count("K = CL/CD"), size_t(0));   // аэродинамическое качество с тягой винтов не имеет смысла
        QCOMPARE(v.count("airframe_CD"), size_t(0));
        QCOMPARE(v["power_total_W"], 900.0);
        QVERIFY(computedVariables(p).contains("CD (с винтами)"));
        // без airframe_* (нет работающих роторов) — прежние подписи
        PointResult q;
        q.coeffs.CL = 0.5;
        q.coeffs.CD = 0.05;
        q.coeffs.filled = Coefficients::kCL | Coefficients::kCD;
        std::map<QString, double> w;
        for (const auto& [n, x] : pointVariables(q)) w[n] = x;
        QCOMPARE(w["CL"], 0.5);
        QCOMPARE(w["K = CL/CD"], 10.0);
        QVERIFY(isPlotOnlyLine("noise_spectrum") && isPlotOnlyLine("noise_spectrum_broadband"));
        QVERIFY(!isPlotOnlyLine("noise_directivity") && !isPlotOnlyLine("wake_wing"));
        QVERIFY(isPlotOnlyLine("ts:alpha_deg") && !isPlotOnlyLine("sim_trajectory"));  // временные ряды sim6dof — не геометрия
        // флаттер (PR 51): V–g и V–f — графики; балка (прогиб, запас, формы) — геометрия
        QVERIFY(isPlotOnlyLine("flutter_zeta:wing:2pi:1") && isPlotOnlyLine("flutter_freq:wing:left:vlm:2"));
        QVERIFY(!isPlotOnlyLine("struct_deflection:wing") && !isPlotOnlyLine("struct_rf:wing") && !isPlotOnlyLine("struct_mode1:wing"));
    }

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

    // ---- вкладка «Анализ», отчёт, подсказки ----
    // Результаты специальных решателей в формате physics (sim6dof PR 48, uncertainty, loads, noise) — заданы числами.
    static void addSpecialResults(ProjectModel& m) {
        CaseResult sim;
        sim.caseId = "sim";
        sim.solverId = "sim6dof";
        PointResult sp;
        Polyline h, v, pw, tr;
        h.name = "ts:height_m";
        v.name = "ts:airspeed_mps";
        pw.name = "ts:power_W";
        tr.name = "sim_trajectory";
        for (int i = 0; i <= 10; ++i) {
            const double t = 0.1 * i;
            h.points.push_back({t, 100 - 2 * t, 0});
            v.points.push_back({t, 20 + t, 0});
            pw.points.push_back({t, 800 + 10 * t, 0});
            tr.points.push_back({-20 * t, 0, 100 - 2 * t});  // оси геометрии: x = −север
            tr.scalar.push_back(t);
        }
        sp.lines = {v, h, pw, tr};
        sim.points.push_back(sp);
        CaseResult unc;
        unc.caseId = "unc";
        unc.solverId = "uncertainty";
        PointResult up;
        up.scalars = {{"static_margin_nominal", 0.12}, {"static_margin_mean", 0.121}, {"static_margin_sd", 0.02},
                      {"static_margin_p05", 0.087}, {"static_margin_p95", 0.153}, {"share(static_margin,cg_x)", 0.7},
                      {"share(static_margin,err:body)", 0.3}, {"power_hover_W_nominal", 2600}, {"power_hover_W_sd", 80},
                      {"share(power_hover_W,mass)", 1.0}};
        unc.points.push_back(up);
        CaseResult ld;
        ld.caseId = "loads_n38";
        ld.solverId = "loads";
        PointResult lp;
        SpanLoad sl;
        sl.surfaceId = "wing";
        sl.y = {0.1, 0.5, 0.9};
        sl.chord = {0.3, 0.25, 0.2};
        sl.cl = {0.5, 0.45, 0.3};
        sl.shear = {100, 50, 10};
        sl.bendingMoment = {60, 20, 2};
        sl.torsion = {-3, -2, -1};
        lp.spanLoads.push_back(sl);
        Polyline vn;
        vn.name = "vn_maneuver";
        vn.points = {{0, 0, 0}, {15, 3.8, 0}, {30, 3.8, 0}};
        lp.lines.push_back(vn);
        lp.scalars = {{"loads_n", 3.8}, {"loads_mass_kg", 16.68}};
        ld.points.push_back(lp);
        CaseResult nz;
        nz.caseId = "noise";
        nz.solverId = "noise";
        PointResult np;
        Polyline spec;
        spec.name = "noise_spectrum";
        spec.points = {{150, 0, 70}, {300, 0, 62}, {450, 0, -3}};
        spec.scalar = {70, 62, -3};
        np.lines.push_back(spec);
        np.scalars = {{"noise_dBA", 77.3}, {"noise_distance_m", 10}, {"noise_OASPL_dB_phi0", 80}, {"noise_OASPL_dB_phi90", 74}};
        nz.points.push_back(np);
        m.project().results = {sim, unc, ld, nz};
    }

    void analysisPageShowsSpecialSolvers() {
        auto m = openModel();
        addSpecialResults(*m);
        AnalysisPage page(m.get());
        page.refreshSources();
        for (int t = 0; t < AnalysisPage::TabCount; ++t) QCOMPARE(page.source(AnalysisPage::Tab(t))->count(), 1);  // у каждой — свой случай
        QCOMPARE(page.source(AnalysisPage::Time)->currentText(), QString("sim [sim6dof]"));
        // время: каналы в порядке линий, по умолчанию высота
        QCOMPARE(page.timeChannels()->count(), 3);
        QCOMPARE(page.timeChannels()->selectedItems().size(), 1);
        QCOMPARE(page.timeChannels()->selectedItems().first()->text(), QString("height_m"));
        QCOMPARE(page.timePlot()->series().size(), 1);
        QCOMPARE(page.timePlot()->series()[0].pts.back(), QPointF(1.0, 98.0));
        // траектория: путь на север 20 м за 1 с, высота 100 → 98
        QCOMPARE(page.trajectoryPlot()->series().size(), 1);
        QCOMPARE(page.trajectoryPlot()->series()[0].pts.back(), QPointF(20.0, 98.0));
        // две величины разной размерности — предупреждение
        page.timeChannels()->item(0)->setSelected(true);
        QCOMPARE(page.timePlot()->series().size(), 2);
        QVERIFY2(page.info(AnalysisPage::Time)->text().contains("разной размерности"), qPrintable(page.info(AnalysisPage::Time)->text()));
        // погрешности
        auto* ut = page.uncertaintyTable();
        QCOMPARE(ut->rowCount(), 2);
        int sm = ut->item(0, 0)->text() == "static_margin" ? 0 : 1;
        QCOMPARE(ut->item(sm, 3)->text(), QString("0.02"));
        QCOMPARE(ut->item(sm, 4)->text(), QString("16.7 %"));
        QCOMPARE(ut->item(sm, 7)->text(), QString("cg_x (70 %)"));
        ut->selectRow(sm);
        QCOMPARE(page.sharesTable()->rowCount(), 2);
        auto* bar = qobject_cast<QProgressBar*>(page.sharesTable()->cellWidget(0, 1));
        QVERIFY(bar && bar->value() == 700);
        // нагрузки: по умолчанию Q, затем Mизг
        QCOMPARE(page.spanPlot()->series().size(), 1);
        QCOMPARE(page.spanPlot()->series()[0].pts.front(), QPointF(0.1, 100.0));
        page.spanQuantity()->setCurrentIndex(1);
        QCOMPARE(page.spanPlot()->series()[0].pts.front(), QPointF(0.1, 60.0));
        page.spanQuantity()->setCurrentIndex(4);  // c·cl
        QVERIFY(std::abs(page.spanPlot()->series()[0].pts.front().y() - 0.15) < 1e-12);
        QCOMPARE(page.vnPlot()->series().size(), 1);
        QCOMPARE(page.loadsTable()->rowCount(), 2);
        // шум: логарифмическая ось, тон ниже 0 дБ не рисуется, направленность из scalars
        QVERIFY(page.spectrumPlot()->logX());
        QCOMPARE(page.spectrumPlot()->series()[0].pts.size(), 2);
        QVERIFY(page.spectrumPlot()->series()[0].stems);
        QCOMPARE(page.directivityPlot()->series()[0].pts.size(), 2);
        QCOMPARE(page.noiseTable()->rowCount(), 2);  // noise_dBA, noise_distance_m (направленность — на графике)
        QVERIFY(page.info(AnalysisPage::Noise)->text().contains("77.3"));
        // без результатов — понятные подсказки, а не пустые графики
        m->project().results.clear();
        page.refreshSources();
        QCOMPARE(page.source(AnalysisPage::Time)->count(), 0);
        QVERIFY(page.timePlot()->series().isEmpty());
        QVERIFY(page.info(AnalysisPage::Uncertainty)->text().contains("uncertainty"));
    }

    void reportPdfAndHtmlFromWindow() {
        auto m = openModel();
        addSpecialResults(*m);
        QTemporaryDir d;
        QString err;
        core::ReportDocument doc;
        QVERIFY2(exportProjectReport(*m, d.filePath("r.pdf"), {0, 1, 2, 3}, {}, "Проверка", &err, &doc), qPrintable(err));
        QFile f(d.filePath("r.pdf"));
        QVERIFY(f.open(QIODevice::ReadOnly));
        const QByteArray pdf = f.readAll();
        QVERIFY(pdf.startsWith("%PDF-"));
        const int pages = int(pdf.count("/Type /Page\n") + pdf.count("/Type /Page\r") + pdf.count("/Type /Page>>") + pdf.count("/Type /Page "));
        int charts = 0;
        for (const auto& b : doc.blocks) charts += b.kind == core::ReportBlock::Kind::Chart;
        QVERIFY2(charts >= 7, qPrintable(QString::number(charts)));     // время ×3, траектория, Q/M/T/cl, V–n, спектр, направленность
        QVERIFY2(pages >= 2, qPrintable(QString::number(pages)));
        QVERIFY(pdf.count("/Subtype /Image") >= charts);               // каждый график — картинка в PDF
        QCOMPARE(QString::fromStdString(doc.title), QString("Проверка"));
        // заглушка помечена в самом отчёте
        QCOMPARE(int(doc.blocks.front().kind), int(core::ReportBlock::Kind::Note));
        QVERIFY(QString::fromStdString(doc.blocks.front().text).contains("заглушкой"));
        QCOMPARE(doc.uncertaintyCases, 1);
        // HTML — то же содержание с SVG
        QVERIFY2(exportProjectReport(*m, d.filePath("r.html"), {2}, {}, {}, &err, &doc), qPrintable(err));
        QFile h(d.filePath("r.html"));
        QVERIFY(h.open(QIODevice::ReadOnly));
        const QByteArray html = h.readAll();
        QVERIFY(html.contains("<svg") && html.contains("loads_n38"));
        QVERIFY(!html.contains("Случай «sim»"));                         // выбран только случай нагрузок
        // ошибки: нет случаев, плохие эталоны — сообщение, файл не пишется
        QVERIFY(!exportProjectReport(*m, d.filePath("x.pdf"), {}, {}, {}, &err));
        QVERIFY(err.contains("случая"));
        {
            QFile bad(d.filePath("bad.json"));
            QVERIFY(bad.open(QIODevice::WriteOnly));
            bad.write("{\"references\": [{\"value\": 1}]}");
        }
        QVERIFY(!exportProjectReport(*m, d.filePath("y.pdf"), {0}, d.filePath("bad.json"), {}, &err));
        QVERIFY2(err.contains("quantity"), qPrintable(err));
        QVERIFY(!QFile::exists(d.filePath("y.pdf")));
        // эталон из окна попадает в сверку
        {
            QFile ok(d.filePath("ok.json"));
            QVERIFY(ok.open(QIODevice::WriteOnly));
            ok.write("{\"references\": [{\"case\": \"loads_n38\", \"point\": 1, \"quantity\": \"loads_n\", \"value\": 3.8, \"tolerance\": 0.01}]}");
        }
        QVERIFY2(exportProjectReport(*m, d.filePath("z.html"), {2}, d.filePath("ok.json"), {}, &err, &doc), qPrintable(err));
        QCOMPARE(doc.comparisonsPassed, 1);
        // диалог: все случаи отмечены
        ReportDialog dlg(m.get());
        QCOMPARE(dlg.selectedResults(), (std::vector<int>{0, 1, 2, 3}));
    }

    void renderChartPixels() {
        core::ReportChart c;
        c.caption = "CL";
        c.xLabel = "α";
        c.yLabel = "CL";
        core::ReportSeries s;
        s.name = "CL";
        s.x = {0, 10};
        s.y = {0, 1};
        c.series.push_back(s);
        const QImage img = renderChart(c, {400, 240}, 2.0);
        QCOMPARE(img.size(), QSize(800, 480));
        // линия палитры (синий #257de0) действительно нарисована
        int blue = 0;
        for (int y = 0; y < img.height(); y += 2)
            for (int x = 0; x < img.width(); x += 2) {
                const QColor q = img.pixelColor(x, y);
                blue += q.blue() > 180 && q.red() < 90 && q.green() > 90 && q.green() < 160;
            }
        QVERIFY2(blue > 50, qPrintable(QString::number(blue)));
    }

    void helpTipsFromBeginnersGuide() {
        QVERIFY(helpTipCount() > 120);
        QVERIFY(helpTip("Скорость V∞").contains("V²"));
        QVERIFY(helpTip("Хорда, м").contains("1.084"));              // без единиц
        QVERIFY(helpTip("Хорда, м:").contains("Re"));
        QVERIFY(helpTip("T front_r, Н").contains("вес"));            // величина ротора без его имени
        QVERIFY(helpTip("M конца rear").contains("Маха"));
        QVERIFY(helpTip("FM rear").contains("0,7"));
        QVERIFY(helpTip("CLα").contains("4,5"));
        QVERIFY(helpTip("запас устойчивости, % САХ").contains("5–15"));
        QVERIFY(helpTip("dCp (яч.)").isEmpty() && helpTip("нет такого").isEmpty() && helpTip("").isEmpty());
        // фильтр: подпись без своей подсказки → справка; своя подсказка не перекрывается
        QLabel l("Угол атаки α");
        QVERIFY(HelpTipFilter::tipFor(&l, {}).contains("срыва"));
        l.setToolTip("своя");
        QVERIFY(HelpTipFilter::tipFor(&l, {}).isEmpty());
        QCheckBox cb("Искать балансировку (α, рули, обороты)");
        QVERIFY(HelpTipFilter::tipFor(&cb, {}).contains("уравновешены"));
        // заголовок столбца таблицы результатов (таблица строится заново после расчёта)
        QTableWidget t(1, 3);
        t.setHorizontalHeaderLabels({"α, °", "CL", "Cnβ"});
        t.resize(600, 200);
        t.show();
        QVERIFY(QTest::qWaitForWindowExposed(&t) || true);
        auto* hv = t.horizontalHeader();
        const int x2 = hv->sectionViewportPosition(2) + hv->sectionSize(2) / 2;
        QVERIFY(HelpTipFilter::tipFor(hv->viewport(), {x2, 5}).contains("флюгерная"));
        const int x1 = hv->sectionViewportPosition(1) + 3;
        QVERIFY(HelpTipFilter::tipFor(hv->viewport(), {x1, 5}).contains("подъёмной силы"));
        // «Анализ» и «Режимы»: подписи с подсказками есть в настоящем окне
        auto m = openModel();
        CasePage cp(m.get());
        int withTip = 0, labels = 0;
        for (auto* lab : cp.findChildren<QLabel*>()) {
            if (lab->text().isEmpty()) continue;
            ++labels;
            withTip += !HelpTipFilter::tipFor(lab, {}).isEmpty() || !lab->toolTip().isEmpty();
        }
        QVERIFY2(withTip >= 10, qPrintable(QString("%1 из %2").arg(withTip).arg(labels)));
    }

#ifdef VTOL_GUI_HAVE_CORE
    // Настоящее ядро: висение tilt-tri → PDF; в отчёте роторы и пределы метода bemt.
    void coreReportHoverPdf() {
        auto m = std::make_unique<ProjectModel>(vtol::core::createEngine(), false);
        QString err;
        QVERIFY2(m->open(kProject, &err), qPrintable(err));
        bool haveBemt = false;
        for (const auto& si : m->engine().solvers()) haveBemt |= si.id == "bemt";
        if (!haveBemt) QSKIP("сборка без physics");
        const RunCase* hover = nullptr;
        for (const auto& c : m->project().cases)
            if (c.id == "hover") hover = &c;
        QVERIFY(hover);
        m->project().results.push_back(m->engine().runBlocking(m->aircraft(), *hover));
        QTemporaryDir d;
        core::ReportDocument doc;
        QVERIFY2(exportProjectReport(*m, d.filePath("hover.pdf"), {0}, {}, {}, &err, &doc), qPrintable(err));
        bool rotors = false, limits = false;
        for (const auto& b : doc.blocks) {
            rotors |= b.kind == core::ReportBlock::Kind::Table && b.table.caption == "Роторы, точка 1" && b.table.rows.size() == 3;
            limits |= b.kind == core::ReportBlock::Kind::Table && b.table.caption.rfind("bemt", 0) == 0;
        }
        QVERIFY(rotors && limits);
        QVERIFY(QFileInfo(d.filePath("hover.pdf")).size() > 20000);
    }
#endif
};

QTEST_MAIN(GuiTests)
#include "test_gui.moc"
