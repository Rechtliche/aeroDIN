// Тесты ядра (vtol::core): JSON, проект, AVL, движок. Без внешних библиотек.
// Реальные данные аппарата (data/) проверяются, если лежат рядом; иначе тест пропускается.
#include <algorithm>
#include <atomic>
#include <condition_variable>
#include <mutex>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

#include "vtol/geom/cpu_state.hpp"
#include "vtol/core/avl_io.hpp"
#include "vtol/core/engine_impl.hpp"
#include "vtol/core/json.hpp"
#include "vtol/core/project_io.hpp"
#include "vtol/geom/lattice.hpp"
#include "vtol/geom/pose.hpp"
#include "vtol/geom/rotor.hpp"
#include "vtol/geom/vtk_io.hpp"

using namespace vtol;
using namespace vtol::core;
namespace fs = std::filesystem;

static int g_fail = 0, g_checks = 0;
#define CHECK(c)                                                                                   \
    do {                                                                                           \
        ++g_checks;                                                                                \
        if (!(c)) { ++g_fail; std::printf("  FAIL %s:%d: %s\n", __FILE__, __LINE__, #c); }        \
    } while (0)
#define CHECK_NEAR(a, b, tol)                                                                      \
    do {                                                                                           \
        ++g_checks;                                                                                \
        double _a = (a), _b = (b);                                                                 \
        if (!(std::fabs(_a - _b) <= (tol))) {                                                      \
            ++g_fail;                                                                              \
            std::printf("  FAIL %s:%d: %s = %.9g, ожидалось %.9g ± %.2g\n", __FILE__, __LINE__, #a, _a, _b, double(tol)); \
        }                                                                                          \
    } while (0)
#define CHECK_THROWS(expr)                                                                         \
    do {                                                                                           \
        ++g_checks;                                                                                \
        bool _t = false;                                                                           \
        try { (void)(expr); } catch (const std::exception&) { _t = true; }                         \
        if (!_t) { ++g_fail; std::printf("  FAIL %s:%d: не бросило: %s\n", __FILE__, __LINE__, #expr); } \
    } while (0)

static std::vector<std::pair<const char*, std::function<void()>>>& tests() {
    static std::vector<std::pair<const char*, std::function<void()>>> t;
    return t;
}
struct Reg { Reg(const char* n, std::function<void()> f) { tests().push_back({n, std::move(f)}); } };
#define TEST(name) static void name(); static Reg reg_##name(#name, name); static void name()

static fs::path tmp() {
    fs::path p = fs::temp_directory_path() / "vtol_core_tests";
    fs::create_directories(p);
    return p;
}
static fs::path data() { return fs::path(VTOL_DATA_DIR); }
static std::string slurp(const fs::path& p) {
    std::ifstream f(p, std::ios::binary);
    std::stringstream s;
    s << f.rdbuf();
    return s.str();
}

// ---------- тестовые решатели ----------
// Тонкая пластина: CL = 2πα, CD = CL²/(π·AR), силы размерные. Пишет findings при α > 12°.
class PlateSolver final : public ISolver {
public:
    explicit PlateSolver(bool ts = true, int sleepMs = 0, bool throwAt5 = false) : ts_(ts), sleep_(sleepMs), thr_(throwAt5) {
        info_ = {"plate", "Пластина", "2πα", CapSurface3D | CapDerivatives, "test", {}};
    }
    const SolverInfo& info() const override { return info_; }
    bool threadSafe() const override { return ts_; }
    PointResult solvePoint(const Aircraft& ac, const FlightCondition& fc, const std::map<std::string, std::string>&,
                           const ProgressSink& sink) override {
        ++calls;
        PointResult r;
        if (thr_ && std::fabs(fc.alphaDeg - 5) < 1e-9) throw std::runtime_error("тестовое исключение");
        for (int k = 0; k < sleep_ / 10; ++k) {
            if (sink.isCancelled()) { r.status = Status::Cancelled; return r; }
            std::this_thread::sleep_for(std::chrono::milliseconds(10));
        }
        double a = deg2rad(fc.alphaDeg);
        double AR = ac.refSpan * ac.refSpan / ac.refArea;
        r.coeffs.CL = 2 * kPi * a;
        r.coeffs.CD = r.coeffs.CL * r.coeffs.CL / (kPi * AR);
        double q = 0.5 * fc.atm.rho * fc.airspeed * fc.airspeed;
        r.total.force = {0, 0, r.coeffs.CL * q * ac.refArea};
        r.total.ref = ac.refPoint;
        r.scalars["chord0_m"] = ac.surfaces.empty() ? 0 : ac.surfaces[0].sections[0].chord;
        r.scalars["rho"] = fc.atm.rho;
        StabilityDerivatives d;
        d.CLa = 2 * kPi;
        d.Cnb = fc.betaDeg < 0 ? -0.01 : 0.05;
        d.neutralPointX = ac.refPoint.x + 0.04;
        d.staticMarginMac = (fc.alphaDeg > 10) ? 0.02 : 0.12;
        r.derivatives = d;
        if (fc.alphaDeg > 12) {
            DesignFinding f;
            f.severity = DesignFinding::Severity::Warning;
            f.code = "stall_margin_low";
            f.category = "performance";
            f.value = fc.alphaDeg;
            f.threshold = 12;
            r.findings.push_back(f);
        }
        sink.report(1.0, "ok");
        return r;
    }
    static inline std::atomic<int> calls{0};

private:
    SolverInfo info_;
    bool ts_;
    int sleep_;
    bool thr_;
};

// Пишет, были ли старшие половины YMM «грязными» в начале solvePoint (см. vtol/geom/cpu_state.hpp).
class YmmProbeSolver final : public ISolver {
public:
    YmmProbeSolver() { info_ = {"ymm_probe", "Проба YMM", "", CapSurface3D, "test", {}}; }
    const SolverInfo& info() const override { return info_; }
    bool threadSafe() const override { return true; }
    PointResult solvePoint(const Aircraft&, const FlightCondition&, const std::map<std::string, std::string>&,
                           const ProgressSink&) override {
        PointResult r;
        r.scalars["ymm_dirty"] = geom::upperVectorStateDirty() ? 1 : 0;
        return r;
    }

private:
    SolverInfo info_;
};

static std::shared_ptr<Registry> testRegistry() {
    auto reg = std::make_shared<Registry>();
    reg->add({"plate", "Пластина", "2πα", CapSurface3D, "test", {}}, [] { return std::make_unique<PlateSolver>(); });
    reg->add({"plate_nts", "Пластина (1 поток)", "", CapSurface3D, "test", {}}, [] { return std::make_unique<PlateSolver>(false); });
    reg->add({"slow", "Медленный", "", CapSurface3D, "test", {}}, [] { return std::make_unique<PlateSolver>(true, 200); });
    reg->add({"throws", "С исключением", "", CapSurface3D, "test", {}}, [] { return std::make_unique<PlateSolver>(true, 0, true); });
    reg->add({"ymm_probe", "Проба YMM", "", CapSurface3D, "test", {}}, [] { return std::make_unique<YmmProbeSolver>(); });
    return reg;
}

// ---------- другие схемы аппаратов (универсальность) ----------
static Aircraft conventionalPlane() {
    Aircraft ac;
    ac.name = "Классика";
    ac.configuration = "conventional";
    ac.refArea = 0.5; ac.refChord = 0.25; ac.refSpan = 2.0; ac.refPoint = {0.3, 0, 0};
    LiftingSurface w;
    w.id = "main"; w.role = SurfaceRole::Wing;
    w.sections = {{{0.2, 0, 0}, 0.25, 3, {"NACA 2412", {}, {}}}, {{0.2, 1.0, 0.05}, 0.25, 1, {"NACA 2412", {}, {}}}};
    w.controls = {{"ail", 0.75, 0.6, 0.95, -20, 20, 0, 1}, {"flap", 0.7, 0.05, 0.55, 0, 40, 1, 0}};
    LiftingSurface h;
    h.id = "stab"; h.role = SurfaceRole::HorizontalTail;
    h.sections = {{{1.0, 0, 0}, 0.15, 0, {"NACA 0009", {}, {}}}, {{1.02, 0.35, 0}, 0.12, 0, {"NACA 0009", {}, {}}}};
    h.controls = {{"elev", 0.7, 0, 1, -25, 25, 1, 0}};
    LiftingSurface f;
    f.id = "fin"; f.role = SurfaceRole::Fin; f.mirrorY = false;
    f.sections = {{{1.0, 0, 0}, 0.18, 0, {"NACA 0009", {}, {}}}, {{1.08, 0, 0.25}, 0.12, 0, {"NACA 0009", {}, {}}}};
    f.controls = {{"rud", 0.7, 0, 1, -25, 25, 1, 0}};
    ac.surfaces = {w, h, f};
    Body b;
    b.id = "pod"; b.shape = SectionShape::Revolution;
    b.stations = {{0, 0, 0, 0, 0}, {0.2, 0.05, 0.05, -0.05, 0}, {0.8, 0.04, 0.04, -0.04, 0}, {1.1, 0, 0, 0, 0}};
    ac.bodies = {b};
    Rotor r;
    r.id = "puller"; r.role = RotorRole::Cruise; r.hub = {-0.02, 0, 0}; r.tiltPivot = r.hub;
    r.tiltMinDeg = r.tiltMaxDeg = 0; r.diameter = 0.3; r.pitchInch = 6; r.blades = 2;
    ac.rotors = {r};
    ac.masses = {{"мотор", 0.2, 1, {0.0, 0, 0}, "propulsion", "", {}}, {"АКБ", 0.5, 1, {0.25, 0, 0}, "battery", "", {}},
                 {"планер", 0.8, 1, {0.4, 0, 0}, "structure", "", {}}};
    return ac;
}

static Aircraft tiltWing() {
    Aircraft ac;
    ac.name = "Tilt-wing"; ac.configuration = "tilt-wing 4 винта";
    ac.refArea = 0.6; ac.refChord = 0.3; ac.refSpan = 2.0; ac.refPoint = {0.5, 0, 0};
    LiftingSurface w;
    w.id = "tw"; w.role = SurfaceRole::Wing;
    w.tilt = TiltJoint{{0.5, 0, 0}, {0, 1, 0}, 0, 95, "wing_tilt"};
    w.sections = {{{0.4, 0, 0}, 0.3, 0, {"NACA 4415", {}, {}}}, {{0.4, 1.0, 0}, 0.3, 0, {"NACA 4415", {}, {}}}};
    ac.surfaces = {w};
    for (int i = 0; i < 4; ++i) {
        Rotor r;
        r.id = "p" + std::to_string(i);
        r.role = RotorRole::LiftAndCruise;
        double y = (i < 2 ? 1 : -1) * (i % 2 ? 0.8 : 0.4);
        r.hub = {0.25, y, 0}; r.tiltPivot = {0.5, y, 0}; r.diameter = 0.35; r.pitchInch = 8; r.tiltMaxDeg = 95;
        r.spin = (i % 2) ? 1 : -1;
        ac.rotors.push_back(r);
    }
    Body nac;
    nac.id = "nac"; nac.shape = SectionShape::Ellipse; nac.tiltWithRotor = "p0"; nac.origin = {0.2, 0.4, 0};
    nac.stations = {{0, 0, 0, 0, 0}, {0.1, 0.03, 0.03, -0.03, 0}, {0.3, 0, 0, 0, 0}};
    ac.bodies = {nac};
    ac.masses = {{"мотор", 0.15, 1, {0.25, 0.4, 0}, "propulsion", "rotor:p0", {}}, {"крыло", 1.0, 1, {0.55, 0, 0}, "structure", "surface:tw", {}}};
    return ac;
}

// ================= JSON =================
TEST(json_roundtrip_and_errors) {
    std::string txt = "\xEF\xBB\xBF{\"b\": 1, \"a\": [1, 2.5, -3e-5], \"s\": \"Привет \\u0410\\n\", \"o\": {\"t\": true, \"n\": null}}";
    Json j = Json::parse(txt);
    CHECK(j.asObject()[0].first == "b");  // порядок ключей сохранён
    CHECK_NEAR(j.at("a")[2].asNumber(), -3e-5, 1e-20);
    CHECK(j.at("s").asString() == "Привет А\n");
    CHECK(j.at("o").at("n").isNull());
    Json k = Json::parse(j.dump());
    CHECK(k.dump() == j.dump());
    CHECK(Json::parse(j.dump(0)).dump() == j.dump());
    CHECK_NEAR(Json::parse(Json(0.1 + 0.2).dump()).asNumber(), 0.1 + 0.2, 0);  // точное представление
    CHECK(Json(std::nan("")).dump() == "null");
    CHECK_THROWS(Json::parse("{\"a\": 1,}"));
    CHECK_THROWS(Json::parse("[1 2]"));
    CHECK_THROWS(Json::parse("{\"a\": 1} x"));
    CHECK_THROWS(Json::parse("\"abc"));
    try {
        Json::parse("{\n\"a\": 1,\n\"b\": tru\n}");
        CHECK(false);
    } catch (const JsonError& e) {
        CHECK(std::string(e.what()).find("строка 3") != std::string::npos);
    }
    Json c = j;  // копия при записи
    c["b"] = 5;
    CHECK_NEAR(j.at("b").asNumber(), 1, 0);
    CHECK_NEAR(c.at("b").asNumber(), 5, 0);
}

TEST(json_merge_keeps_unknown) {
    Json orig = Json::parse(R"({"x":1,"keep":{"_note":"мой"},"arr":[{"id":"a","extra":7,"v":1},{"id":"b","v":2}],"af":{"file":"a.dat","name":"A"}})");
    Json fresh = Json::parse(R"({"x":2,"arr":[{"id":"a","v":10},{"id":"b","v":20}],"af":{"name":"A","xy":[[1,0],[0,0]]}})");
    mergeInto(orig, fresh);
    CHECK_NEAR(orig.at("x").asNumber(), 2, 0);
    CHECK(orig.at("keep").at("_note").asString() == "мой");
    CHECK_NEAR(orig.at("arr")[0].at("extra").asNumber(), 7, 0);
    CHECK_NEAR(orig.at("arr")[0].at("v").asNumber(), 10, 0);
    CHECK(!orig.at("af").contains("xy"));  // профиль из файла не раздувается точками
    Json fresh2 = Json::parse(R"({"arr":[{"id":"a","v":1}]})");
    mergeInto(orig, fresh2);  // другая длина массива — замена
    CHECK(orig.at("arr").size() == 1);
    CHECK(!orig.at("arr")[0].contains("extra"));
}

// ================= Проект =================
TEST(project_real_tilt_tri) {
    fs::path p = data() / "vtol_tilt_tri_rev7.4.vtol.json";
    if (!fs::exists(p)) { std::printf("  (нет %s — пропуск)\n", p.string().c_str()); return; }
    auto eng = createEngine(testRegistry());
    Project pr = eng->loadProject(p.string());
    CHECK(pr.aircraft.surfaces.size() >= 2);
    CHECK(pr.aircraft.rotors.size() == 3);
    CHECK(!pr.cases.empty());
    CHECK_NEAR(pr.aircraft.refArea, 0.95, 0.01);
    auto errs = eng->validate(pr.aircraft);
    for (const auto& e : errs) std::printf("  замечание validate: %s\n", e.c_str());
    CHECK(errs.empty());
    // Путь сетки стал абсолютным и существует
    for (const auto& b : pr.aircraft.bodies)
        if (!b.meshFile.empty()) CHECK(fs::path(b.meshFile).is_absolute());
    // Сохранить в копию рядом с data (чтобы относительные пути остались теми же) и перечитать
    fs::path copy = data() / "_core_test_copy.vtol.json";
    eng->saveProject(pr, copy.string());
    Json orig = Json::loadFile(p.string()), saved = Json::loadFile(copy.string());
    for (const auto& [k, v] : orig.asObject()) CHECK(saved.contains(k));   // ни один верхний ключ не потерян
    if (orig.contains("reference")) CHECK(saved.at("reference").dump() == orig.at("reference").dump());
    if (orig.contains("assumptions")) CHECK(saved.at("assumptions").dump() == orig.at("assumptions").dump());
    // meshFile в файле — относительный, как был
    for (size_t i = 0; i < orig.at("aircraft").at("bodies").size(); ++i)
        CHECK(saved.at("aircraft").at("bodies")[i].value("meshFile", "") == orig.at("aircraft").at("bodies")[i].value("meshFile", ""));
    Project pr2 = eng->loadProject(copy.string());
    CHECK(toJson(pr2.aircraft).dump() == toJson(pr.aircraft).dump());
    CHECK(pr2.cases.size() == pr.cases.size());
    for (size_t i = 0; i < pr.cases.size(); ++i) CHECK(toJson(pr2.cases[i]).dump() == toJson(pr.cases[i]).dump());
    // повторное сохранение идемпотентно
    eng->saveProject(pr2, copy.string());
    CHECK(slurp(copy) == saved.dump() + "\n");
    fs::remove(copy);
}

TEST(rotor_inertia_units_v07) {
    // В файле в мм момент инерции — в кг·мм² (как inertiaOwn и как его даёт Inventor)
    fs::path p = tmp() / "rotor_mm.vtol.json";
    std::ofstream(p, std::ios::binary) << R"({"format":"vtol-project","formatVersion":"0.2","units":{"length":"mm"},
      "aircraft":{"name":"t","refArea":950000,"refChord":322,"refSpan":3000,"refPoint":[0,0,0],
        "rotors":[{"id":"r","hub":[100,0,0],"diameter":560,"inertiaKgM2":1600}]}})";
    auto d = loadProjectDocument(p.string());
    CHECK_NEAR(d.project.aircraft.rotors[0].inertiaKgM2, 1.6e-3, 1e-15);
    saveProjectDocument(d.project, p.string(), d.doc);
    Json s = Json::loadFile(p.string());
    CHECK_NEAR(s.at("aircraft").at("rotors")[0].at("inertiaKgM2").asNumber(), 1.6e-3, 1e-15);
}

TEST(structure_units_v08) {
    // Размеры сечения — в единицах файла (мм), материалы и жёсткости Explicit — в СИ
    fs::path p = tmp() / "struct_mm.vtol.json";
    std::ofstream(p, std::ios::binary) << R"({"format":"vtol-project","formatVersion":"0.2","units":{"length":"mm"},
      "aircraft":{"name":"t","refArea":950000,"refChord":322,"refSpan":3000,"refPoint":[0,0,0],
        "materials":[{"id":"cf","E":1.2e11,"G":4.5e9,"density":1550}],
        "surfaces":[{"id":"w","sections":[{"leadingEdge":[0,0,0],"chord":384,"airfoil":{"name":"NACA 4412"}},
                                           {"leadingEdge":[0,1500,0],"chord":250,"airfoil":{"name":"NACA 4412"}}],
          "structure":{"members":[{"kind":"Tube","material":"cf","sStart":0,"sEnd":1200,"outerDiameter":25,"wall":1},
                                  {"kind":"Explicit","sStart":1200,"sEnd":1500,"EI":300,"GJ":150}]}}]}})";
    auto d = loadProjectDocument(p.string());
    const auto& m = d.project.aircraft.surfaces[0].structure->members;
    CHECK_NEAR(m[0].sEnd, 1.2, 1e-12);
    CHECK_NEAR(m[0].outerDiameter, 0.025, 1e-12);
    CHECK_NEAR(m[0].wall, 0.001, 1e-12);
    CHECK_NEAR(m[1].EI, 300, 0);
    CHECK_NEAR(d.project.aircraft.materials[0].E, 1.2e11, 0);
    CHECK_NEAR(d.project.aircraft.surfaces[0].structure->elasticAxisXc, -1, 0);
    auto eng = createEngine(testRegistry());
    CHECK(eng->validate(d.project.aircraft).empty());
}

TEST(project_units_bom_errors_v01) {
    fs::path p = tmp() / "mm.vtol.json";
    std::ofstream(p, std::ios::binary) << "\xEF\xBB\xBF" << R"({"format":"vtol-project","formatVersion":"0.1","units":{"length":"mm"},
      "aircraft":{"name":"t","refArea":950000,"refChord":322,"refSpan":3000,"refPoint":[794.5,0,132],
        "surfaces":[{"id":"w","sections":[{"leadingEdge":[700,0,0],"chord":384,"airfoil":{"name":"NACA 4412"}},
                                           {"leadingEdge":[733,1500,0],"chord":250,"airfoil":{"name":"NACA 4412"}}]}]},
      "cases":[{"id":"c","solverId":"plate","base":{"airspeed":20,"altitude":1000},"sweeps":[{"param":"alpha","from":0,"to":4,"step":2}],"options":{"n":3,"flag":true}}]})";
    auto d = loadProjectDocument(p.string());
    CHECK_NEAR(d.project.aircraft.refArea, 0.95, 1e-12);
    CHECK_NEAR(d.project.aircraft.surfaces[0].sections[1].leadingEdge.y, 1.5, 1e-12);
    CHECK(d.project.aircraft.surfaces[0].role == SurfaceRole::Other);   // v0.1: значения по умолчанию
    CHECK(!d.project.aircraft.surfaces[0].tilt);
    CHECK_NEAR(d.project.cases[0].base.atm.rho, Atmosphere::isa(1000).rho, 1e-12);  // без atm — ISA по высоте
    CHECK(d.project.cases[0].options.at("n") == "3");
    CHECK(d.project.cases[0].options.at("flag") == "1");
    // Сохранение пишет в метрах
    saveProjectDocument(d.project, p.string(), d.doc);
    Json s = Json::loadFile(p.string());
    CHECK(s.at("units").at("length").asString() == "m");
    CHECK_NEAR(s.at("aircraft").at("refChord").asNumber(), 0.322, 1e-12);
    CHECK(s.at("formatVersion").asString() == "0.2");
    // Ошибки с понятным текстом
    fs::path bad = tmp() / "bad.vtol.json";
    std::ofstream(bad) << R"({"format":"vtol-project","aircraft":{"surfaces":[{"id":"w","role":"Крыло","sections":[]}]}})";
    try {
        loadProjectDocument(bad.string());
        CHECK(false);
    } catch (const std::exception& e) {
        std::string m = e.what();
        CHECK(m.find("surfaces[0]") != std::string::npos);
        CHECK(m.find("role") != std::string::npos);
    }
    std::ofstream(bad) << R"({"format":"other"})";
    CHECK_THROWS(loadProjectDocument(bad.string()));
    std::ofstream(bad) << R"({"format":"vtol-project","formatVersion":"1.0","aircraft":{}})";
    CHECK_THROWS(loadProjectDocument(bad.string()));
}

TEST(project_v03_fields_roundtrip) {
    Project p;
    p.aircraft = tiltWing();
    p.aircraft.rotors[0].ducted = true;
    p.aircraft.rotors[0].ductChord = 0.05;
    p.aircraft.rotors[1].variablePitch = true;
    p.aircraft.rotors[2].coaxialWith = "p3";
    p.aircraft.rotors[0].mountedOn = p.aircraft.surfaces[0].id;  // v0.6
    p.aircraft.rotors[0].mountedSide = -1;
    p.aircraft.rotors[1].inertiaKgM2 = 1.6e-3;  // v0.7
    {  // v0.8: материалы и силовой набор
        StructuralMaterial cf;
        cf.id = "cf"; cf.E = 1.2e11; cf.G = 4.5e9; cf.density = 1550; cf.allowBending = 6e8; cf.source = "тест";
        p.aircraft.materials = {cf};
        SurfaceStructure ss;
        ss.elasticAxisXc = 0.3;
        StructuralMember tube;
        tube.name = "лонжерон"; tube.kind = StructuralMember::Kind::Tube; tube.material = "cf";
        tube.sStart = 0; tube.sEnd = 1.2; tube.outerDiameter = 0.025; tube.wall = 0.001;
        StructuralMember ex;
        ex.name = "законцовка"; ex.kind = StructuralMember::Kind::Explicit; ex.sStart = 1.2; ex.sEnd = 1.5;
        ex.EI = 300; ex.EIchord = 2000; ex.GJ = 150; ex.massPerLength = 0.2; ex.inertiaPerLength = 1e-3; ex.torsion = true;
        StructuralMember skin;
        skin.kind = StructuralMember::Kind::Skin; skin.material = "cf"; skin.sStart = 0; skin.sEnd = 1.5;
        skin.wall = 3e-4; skin.xcFront = 0.0; skin.xcRear = 0.6; skin.bending = false;
        ss.members = {tube, ex, skin};
        p.aircraft.surfaces[0].structure = ss;
    }
    p.aircraft.bodies[0].shape = SectionShape::SuperEllipse;
    p.aircraft.bodies[0].superEllipseExponent = 3.5;
    p.aircraft.masses[0].inertiaOwn = Mat3{{{1e-4, 0, 0}, {0, 2e-4, 0}, {0, 0, 3e-4}}};
    RunCase rc;
    rc.id = "tr";
    rc.solverId = "plate";
    rc.base.airspeed = 12;
    rc.base.controlsDeg["wing_tilt"] = 30;
    rc.base.rotors["p1"] = {45, 5000, 0, 2.5, false};
    rc.sweeps = {{Sweep::Param::Geometry, "surfaces/tw/sections/1/chord", 0.2, 0.3, 0.05}, {Sweep::Param::Altitude, "", 0, 2000, 1000}};
    p.cases = {rc};
    fs::path f = tmp() / "tw.vtol.json";
    saveProjectDocument(p, f.string(), Json());
    auto d = loadProjectDocument(f.string());
    CHECK(toJson(d.project.aircraft).dump() == toJson(p.aircraft).dump());
    CHECK(toJson(d.project.cases[0]).dump() == toJson(p.cases[0]).dump());
    CHECK(d.project.aircraft.surfaces[0].tilt->controlName == "wing_tilt");
    CHECK(d.project.aircraft.surfaces[0].role == SurfaceRole::Wing);
    CHECK(d.project.aircraft.rotors[0].role == RotorRole::LiftAndCruise);
    CHECK(d.project.aircraft.rotors[0].mountedOn == p.aircraft.surfaces[0].id);
    CHECK(d.project.aircraft.rotors[0].mountedSide == -1);
    CHECK_NEAR(d.project.aircraft.rotors[1].inertiaKgM2, 1.6e-3, 0);
    CHECK(d.project.aircraft.materials.size() == 1 && d.project.aircraft.materials[0].E == 1.2e11);
    CHECK(d.project.aircraft.surfaces[0].structure && d.project.aircraft.surfaces[0].structure->members.size() == 3);
    CHECK(d.project.aircraft.surfaces[0].structure->members[1].kind == StructuralMember::Kind::Explicit);
    CHECK_NEAR(d.project.aircraft.surfaces[0].structure->members[1].GJ, 150, 0);
    CHECK(!d.project.aircraft.surfaces[0].structure->members[2].bending);
    CHECK_NEAR(d.project.aircraft.rotors[0].inertiaKgM2, 0, 0);  // не задан — 0 и не пишется
    CHECK(d.project.aircraft.bodies[0].shape == SectionShape::SuperEllipse);
    CHECK_NEAR(d.project.cases[0].base.rotors.at("p1").collectiveDeg, 2.5, 0);
    CHECK(!d.project.cases[0].base.rotors.at("p1").enabled);
    CHECK(d.project.cases[0].sweeps[0].param == Sweep::Param::Geometry);
    CHECK_NEAR((*d.project.aircraft.masses[0].inertiaOwn)[2][2], 3e-4, 1e-15);
}

// ================= AVL =================
TEST(avl_all_user_files_parse) {
    fs::path dir = data() / "avl";
    if (!fs::exists(dir)) { std::printf("  (нет %s — пропуск)\n", dir.string().c_str()); return; }
    int n = 0;
    for (const auto& e : fs::directory_iterator(dir)) {
        if (e.path().extension() != ".avl") continue;
        ++n;
        try {
            AvlImport im = readAvl(e.path().string());
            CHECK(im.aircraft.surfaces.size() >= 2);
            CHECK(im.aircraft.refArea > 0);
            for (const auto& s : im.aircraft.surfaces) CHECK(s.sections.size() >= 2);
        } catch (const std::exception& ex) {
            ++g_fail;
            std::printf("  FAIL %s: %s\n", e.path().filename().string().c_str(), ex.what());
        }
    }
    std::printf("  разобрано файлов .avl: %d\n", n);
    CHECK(n >= 40);
}

// Геометрия поверхности как функция eta (доля полуразмаха): передняя кромка, хорда, установка.
static void stationAt(const LiftingSurface& s, double eta, Vec3& le, double& chord, double& inc) {
    geom::SpanParam sp = geom::spanParam(s);
    double acc = 0;
    for (size_t i = 0; i < sp.segLength.size(); ++i) {
        double e0 = acc / sp.total, e1 = (acc + sp.segLength[i]) / sp.total;
        if (eta <= e1 + 1e-12 || i + 1 == sp.segLength.size()) {
            double t = std::clamp((eta - e0) / (e1 - e0), 0.0, 1.0);
            const auto &A = s.sections[i], &B = s.sections[i + 1];
            le = A.leadingEdge + (B.leadingEdge - A.leadingEdge) * t;
            chord = A.chord + (B.chord - A.chord) * t;
            inc = A.incidenceDeg + (B.incidenceDeg - A.incidenceDeg) * t;
            return;
        }
        acc += sp.segLength[i];
    }
}
// Отличие геометрии двух аппаратов (независимо от того, как поверхность разбита на сечения).
static double latticeDiff(const Aircraft& a, const Aircraft& b) {
    if (a.surfaces.size() != b.surfaces.size()) return 1e9;
    double d = 0;
    for (size_t k = 0; k < a.surfaces.size(); ++k) {
        const auto &A = a.surfaces[k], &B = b.surfaces[k];
        if (A.mirrorY != B.mirrorY) return 1e9;
        for (int i = 0; i <= 200; ++i) {
            double e = i / 200.0, ca, cb, ia, ib;
            Vec3 la, lb;
            stationAt(A, e, la, ca, ia);
            stationAt(B, e, lb, cb, ib);
            d = std::max({d, (la - lb).norm(), std::fabs(ca - cb), std::fabs(ia - ib) * 1e-3});
        }
        if (A.sections.front().airfoil.name != B.sections.front().airfoil.name) return 1e9;
    }
    return d;
}

TEST(avl_full_r73_values_and_roundtrip) {
    fs::path p = data() / "avl" / "vtol_full_r73.avl";
    if (!fs::exists(p)) { std::printf("  (нет %s — пропуск)\n", p.string().c_str()); return; }
    AvlImport im = readAvl(p.string());
    const Aircraft& ac = im.aircraft;
    CHECK_NEAR(ac.refArea, 0.951, 1e-12);
    CHECK_NEAR(ac.refChord, 0.322, 1e-12);
    CHECK_NEAR(ac.refPoint.x, 0.7941, 1e-12);
    CHECK_NEAR(im.header.cdp, 0.018, 1e-12);
    CHECK(ac.surfaces.size() == 2);
    const auto& w = ac.surfaces[0];
    CHECK(w.mirrorY);
    CHECK(w.sections.size() == 4);
    CHECK_NEAR(w.sections[0].incidenceDeg, 2.0, 1e-12);  // ANGLE 2 + Ainc 0
    CHECK(w.sections[0].airfoil.name == "NACA 4412");
    CHECK(w.controls.size() == 1);
    CHECK(w.controls[0].name == "aileron");
    CHECK_NEAR(w.controls[0].gainAnti, 1, 0);
    CHECK_NEAR(w.controls[0].gainSym, 0, 0);
    CHECK_NEAR(w.controls[0].etaStart, 0.8 / 1.5, 1e-9);
    CHECK_NEAR(w.controls[0].etaEnd, 1.45 / 1.5, 1e-9);
    const auto& v = ac.surfaces[1];
    CHECK_NEAR(v.sections[0].chord, 0.41, 1e-12);
    CHECK_NEAR(v.sections[1].chord, 0.29, 1e-12);
    CHECK_NEAR(v.sections[0].incidenceDeg, -2.0, 1e-12);
    CHECK(v.controls.size() == 2);   // elevator (sym) + rudder (anti)
    bool el = false, ru = false;
    for (const auto& c : v.controls) {
        if (c.name == "elevator") { el = true; CHECK_NEAR(c.gainSym, 1, 0); CHECK_NEAR(c.gainAnti, 0, 0); CHECK_NEAR(c.hingeChordFrac, 0.705, 1e-12); }
        if (c.name == "rudder") { ru = true; CHECK_NEAR(c.gainAnti, 1, 0); CHECK_NEAR(c.gainSym, 0, 0); }
    }
    CHECK(el && ru);
    CHECK(ac.bodies.size() == 2);
    const Body* nac = nullptr;
    for (const auto& b : ac.bodies) if (b.mirrorY) nac = &b;
    CHECK(nac != nullptr);
    if (nac) {
        CHECK_NEAR(nac->origin.y, 0.75, 1e-12);
        CHECK_NEAR(nac->origin.z, 0.1715, 1e-12);
        CHECK(nac->stations.size() > 20);
    }
    // Экспорт -> импорт: та же геометрия
    fs::path out = tmp() / "rt.avl";
    writeAvl(ac, out.string(), im.header);
    AvlImport im2 = readAvl(out.string());
    CHECK_NEAR(latticeDiff(ac, im2.aircraft), 0, 1e-9);
    CHECK(im2.aircraft.bodies.size() == ac.bodies.size());
    for (size_t i = 0; i < ac.bodies.size() && i < im2.aircraft.bodies.size(); ++i) {
        const auto &A = ac.bodies[i], &B = im2.aircraft.bodies[i];
        CHECK(A.stations.size() == B.stations.size());
        double d = 0;
        for (size_t k = 0; k < std::min(A.stations.size(), B.stations.size()); ++k)
            d = std::max({d, std::fabs(A.stations[k].x - B.stations[k].x), std::fabs(A.stations[k].zTop - B.stations[k].zTop),
                          std::fabs(A.stations[k].zBottom - B.stations[k].zBottom), std::fabs(A.stations[k].halfWidth - B.stations[k].halfWidth)});
        CHECK_NEAR(d, 0, 1e-9);
        CHECK((A.origin - B.origin).norm() < 1e-12);
        CHECK(A.mirrorY == B.mirrorY);
    }
    // Рули после круга — те же (имена, коэффициенты, диапазоны)
    for (size_t s = 0; s < ac.surfaces.size(); ++s) {
        const auto &A = ac.surfaces[s].controls, &B = im2.aircraft.surfaces[s].controls;
        CHECK(A.size() == B.size());
        for (const auto& c : A) {
            bool found = false;
            for (const auto& d : B)
                if (d.name == c.name) {
                    found = true;
                    CHECK_NEAR(d.etaStart, c.etaStart, 1e-9);
                    CHECK_NEAR(d.etaEnd, c.etaEnd, 1e-9);
                    CHECK_NEAR(d.gainSym, c.gainSym, 0);
                    CHECK_NEAR(d.gainAnti, c.gainAnti, 0);
                }
            CHECK(found);
        }
    }
    // Наш руль с sym+anti (ruddervator) -> "_sym"/"_anti" в AVL -> снова один руль
    Aircraft rv = ac;
    rv.surfaces[1].controls = {{"ruddervator", 0.71, 0, 1, -20, 20, 1, 1}};
    fs::path out2 = tmp() / "rv.avl";
    writeAvl(rv, out2.string());
    std::string txt = slurp(out2);
    CHECK(txt.find("ruddervator_sym") != std::string::npos);
    CHECK(txt.find("ruddervator_anti") != std::string::npos);
    auto im3 = readAvl(out2.string());
    CHECK(im3.aircraft.surfaces[1].controls.size() == 1);
    CHECK(im3.aircraft.surfaces[1].controls[0].name == "ruddervator");
    CHECK_NEAR(im3.aircraft.surfaces[1].controls[0].gainSym, 1, 0);
    CHECK_NEAR(im3.aircraft.surfaces[1].controls[0].gainAnti, 1, 0);
    // Элерон с границами не в сечениях: экспорт добавляет сечения, геометрия та же
    Aircraft ail = ac;
    ail.surfaces[0].controls[0].etaStart = 0.4;
    writeAvl(ail, out2.string());
    auto im4 = readAvl(out2.string());
    CHECK_NEAR(im4.aircraft.surfaces[0].controls[0].etaStart, 0.4, 1e-9);
    CHECK(im4.aircraft.surfaces[0].sections.size() == 5);
}

TEST(avl_mass_file) {
    fs::path p = data() / "avl" / "vtol.mass";
    if (!fs::exists(p)) { std::printf("  (нет %s — пропуск)\n", p.string().c_str()); return; }
    auto ms = readAvlMass(p.string());
    Aircraft ac;
    ac.masses = ms;
    LiftingSurface w;
    w.role = SurfaceRole::Wing;
    w.sections = {{{0.7, 0, 0.1665}, 0.384, 2, {"NACA 4412", {}, {}}}, {{0.7335, 1.5, 0.1665}, 0.25, 2, {"NACA 4412", {}, {}}}};
    ac.surfaces = {w};
    MassProperties mp = simpleMassProperties(ac, {});
    std::printf("  vtol.mass: позиций %zu, масса %.4f кг, ЦТ x %.4f y %.5f z %.4f м\n", ms.size(), mp.mass, mp.cg.x, mp.cg.y, mp.cg.z);
    CHECK_NEAR(mp.mass, 16.62, 0.005 * 16.62);   // допуск 0,5 % (CONTRIBUTING)
    CHECK_NEAR(mp.cg.x, 0.7941, 0.002);          // ±2 мм
    CHECK_NEAR(mp.cg.y, 0.0, 1e-3);
    CHECK(mp.inertia[0][0] > mp.inertia[1][1] * 0.3);  // крыло 3 м: Ixx заметный
    // Запись -> чтение без потерь
    fs::path out = tmp() / "m.mass";
    writeAvlMass(ms, out.string());
    auto ms2 = readAvlMass(out.string());
    CHECK(ms2.size() == ms.size());
    Aircraft ac2 = ac;
    ac2.masses = ms2;
    MassProperties mp2 = simpleMassProperties(ac2, {});
    CHECK_NEAR(mp2.mass, mp.mass, 1e-9);
    CHECK((mp2.cg - mp.cg).norm() < 1e-9);
    // Множители и единицы
    std::ofstream(out) << "Lunit = 0.001 m\nMunit = 0.001 kg\n* 2 1 1 1 1 1 1\n+ 0 10 0 0 0 0 0\n500 100 0 0 ! груз\n";
    auto m3 = readAvlMass(out.string());
    CHECK(m3.size() == 1);
    CHECK_NEAR(m3[0].mass, 1.0, 1e-12);          // 500·2 г
    CHECK_NEAR(m3[0].position.x, 0.11, 1e-12);   // (100+10) мм
    CHECK(m3[0].name == "груз");
}

TEST(avl_errors) {
    fs::path p = tmp() / "bad.avl";
    std::ofstream(p) << "t\n0\n0 0 0\n1 1 1\n0 0 0\nSURFACE\nW\n8 1 10 1\nSECTION\n0 0 0 1 0\nNACA\n44X\n";
    try {
        readAvl(p.string());
        CHECK(false);
    } catch (const std::exception& e) {
        std::string m = e.what();
        CHECK(m.find("строка") != std::string::npos);
        CHECK(m.find("NACA") != std::string::npos);
    }
    std::ofstream(p) << "t\n0\n0 0 0\n1 1 1\n0 0 0\nWHAT\n";
    CHECK_THROWS(readAvl(p.string()));
    // Проверка №1, п. 7: Xhinge < 0 в AVL — руль у передней кромки; контракт его не выражает -> ошибка, не подмена
    auto ctl = [&](const char* xh) {
        std::ofstream(p) << "t\n0\n0 0 0\n1 1 1\n0 0 0\nSURFACE\nW\n8 1 10 1\nYDUPLICATE\n0\n"
                            "SECTION\n0 0 0 1 0\nNACA\n0012\nCONTROL\nslat 1 " << xh << " 0 0 0 1\n"
                            "SECTION\n0 1 0 1 0\nNACA\n0012\nCONTROL\nslat 1 " << xh << " 0 0 0 1\n";
        std::string m;
        try { readAvl(p.string()); } catch (const std::exception& e) { m = e.what(); }
        return m;
    };
    CHECK(ctl("-0.2").find("передней кромки") != std::string::npos);
    CHECK(ctl("1.5").find("Xhinge") != std::string::npos);
    CHECK(ctl("1").find("Xhinge") != std::string::npos);
    {   // Xhinge = 0 — цельноповоротная поверхность: читается, все панели отклоняются, validate без ошибок
        CHECK(ctl("0").empty());
        auto am = readAvl(p.string());
        CHECK(am.aircraft.surfaces[0].controls.size() == 1);
        CHECK_NEAR(am.aircraft.surfaces[0].controls[0].hingeChordFrac, 0, 0);
        auto eng0 = createEngine(testRegistry());
        auto ve = eng0->validate(am.aircraft);
        CHECK(std::none_of(ve.begin(), ve.end(), [](const std::string& x) { return x.find("hingeChordFrac") != std::string::npos; }));
        FlightCondition fc;
        fc.controlsDeg["slat"] = 5;
        auto l0 = geom::buildLattice(am.aircraft, FlightCondition{}), l5 = geom::buildLattice(am.aircraft, fc);
        CHECK(l0.panels.size() == l5.panels.size());
        size_t moved = 0;
        for (size_t k = 0; k < l5.panels.size(); ++k)
            if ((l5.panels[k].normal - l0.panels[k].normal).norm() > 1e-6) ++moved;
        CHECK(moved == l5.panels.size());   // отклоняется вся хорда
        Aircraft neg = am.aircraft;
        neg.surfaces[0].controls[0].hingeChordFrac = -0.1;
        auto vn = eng0->validate(neg);
        CHECK(std::any_of(vn.begin(), vn.end(), [](const std::string& x) { return x.find("hingeChordFrac") != std::string::npos; }));
    }
    CHECK(ctl("0.7").empty());
    auto okc = readAvl(p.string());
    CHECK(okc.aircraft.surfaces.size() == 1 && okc.aircraft.surfaces[0].controls.size() == 1);
    CHECK_NEAR(okc.aircraft.surfaces[0].controls[0].hingeChordFrac, 0.7, 1e-12);
}

// ================= Движок =================
TEST(sweeps_expand) {
    Aircraft ac = conventionalPlane();
    RunCase rc;
    rc.base.label = "база";
    rc.sweeps = {{Sweep::Param::Alpha, "", -4, 14, 1}};
    auto pts = expandSweeps(rc, ac);
    CHECK(pts.size() == 19);
    CHECK_NEAR(pts.back().condition.alphaDeg, 14, 1e-12);
    CHECK(pts[0].condition.label.find("база") == 0);
    rc.sweeps = {{Sweep::Param::Airspeed, "", 10, 20, 5}, {Sweep::Param::Beta, "", -2, 2, 2}};
    pts = expandSweeps(rc, ac);
    CHECK(pts.size() == 9);
    CHECK_NEAR(pts[3].condition.airspeed, 15, 1e-12);   // внешний цикл — sweeps[0]
    CHECK_NEAR(pts[3].condition.betaDeg, -2, 1e-12);
    CHECK(expandSweeps({"", {}, {{Sweep::Param::Alpha, "", 0, 1, 0.1}}, "", {}, false}, ac).size() == 11);  // плавающий шаг
    CHECK(expandSweeps({"", {}, {{Sweep::Param::Alpha, "", 5, -5, -2.5}}, "", {}, false}, ac).size() == 5);
    CHECK_THROWS(expandSweeps({"", {}, {{Sweep::Param::Alpha, "", 0, 5, 0}}, "", {}, false}, ac));
    CHECK_THROWS(expandSweeps({"", {}, {{Sweep::Param::Alpha, "", 0, 5, -1}}, "", {}, false}, ac));
    // tilt без target — все роторы
    Aircraft tw = tiltWing();
    rc.sweeps = {{Sweep::Param::Tilt, "", 0, 90, 45}};
    pts = expandSweeps(rc, tw);
    CHECK(pts.size() == 3);
    CHECK(pts[2].condition.rotors.size() == 4);
    CHECK_NEAR(pts[2].condition.rotors.at("p3").tiltDeg, 90, 0);
    rc.sweeps = {{Sweep::Param::Tilt, "нет", 0, 90, 45}};
    CHECK_THROWS(expandSweeps(rc, tw));
    {
        // tilt без target: неподвижный ротор (tiltMin == tiltMax) не трогается, угол ограничен пределами ротора
        Aircraft t2 = tiltWing();
        t2.rotors[3].tiltMaxDeg = 80;  // p3 наклоняется только до 80°
        Rotor tail;
        tail.id = "tail"; tail.role = RotorRole::Lift; tail.hub = {1.0, 0, 0.1}; tail.tiltPivot = tail.hub;
        tail.tiltMinDeg = tail.tiltMaxDeg = 90; tail.diameter = 0.3; tail.pitchInch = 6;
        t2.rotors.push_back(tail);
        RunCase rt;
        rt.base.rotors["tail"].tiltDeg = 90;
        rt.sweeps = {{Sweep::Param::Tilt, "", 0, 90, 45}};
        auto pt = expandSweeps(rt, t2);
        CHECK(pt.size() == 3);
        for (const auto& sp : pt) CHECK_NEAR(sp.condition.rotors.at("tail").tiltDeg, 90, 0);  // было 0, 45, 90
        CHECK_NEAR(pt[0].condition.rotors.at("p0").tiltDeg, 0, 0);
        CHECK_NEAR(pt[1].condition.rotors.at("p3").tiltDeg, 45, 0);
        CHECK_NEAR(pt[2].condition.rotors.at("p0").tiltDeg, 90, 0);
        CHECK_NEAR(pt[2].condition.rotors.at("p3").tiltDeg, 80, 0);  // было 90
        CHECK(pt[2].condition.label.find("огр.") != std::string::npos);
        CHECK(pt[1].condition.label.find("огр.") == std::string::npos);
        // явный target: наклоняемый ротор ограничен, неподвижный — ошибка
        rt.sweeps = {{Sweep::Param::Tilt, "p3", 60, 100, 20}};
        pt = expandSweeps(rt, t2);
        CHECK_NEAR(pt[2].condition.rotors.at("p3").tiltDeg, 80, 0);
        CHECK(pt[2].condition.rotors.count("p0") == 0);
        rt.sweeps = {{Sweep::Param::Tilt, "tail", 0, 90, 45}};
        CHECK_THROWS(expandSweeps(rt, t2));
        // ни одного наклоняемого ротора — ошибка, а не молчаливая серия одинаковых точек
        rt.sweeps = {{Sweep::Param::Tilt, "", 0, 90, 45}};
        CHECK_THROWS(expandSweeps(rt, ac));
    }
    // высота -> ISA
    rc.sweeps = {{Sweep::Param::Altitude, "", 0, 3000, 1500}};
    pts = expandSweeps(rc, ac);
    CHECK_NEAR(pts[2].condition.atm.rho, Atmosphere::isa(3000).rho, 1e-12);
    // геометрия
    rc.sweeps = {{Sweep::Param::Geometry, "surfaces/stab/sections/1/chord", 0.10, 0.14, 0.02}};
    pts = expandSweeps(rc, ac);
    CHECK(pts.size() == 3);
    CHECK(pts[1].aircraft != nullptr);
    CHECK_NEAR(pts[1].aircraft->surfaces[1].sections[1].chord, 0.12, 1e-12);
    CHECK_NEAR(pts[1].aircraft->surfaces[1].sections[0].chord, 0.15, 1e-12);   // остальное не тронуто
    CHECK_NEAR(setAircraftParameter(ac, "surfaces/1/sections/0/leadingEdge/0", 1.2).surfaces[1].sections[0].leadingEdge.x, 1.2, 1e-12);
    CHECK_NEAR(setAircraftParameter(ac, "refPoint/0", 0.33).refPoint.x, 0.33, 1e-12);
    CHECK_THROWS(setAircraftParameter(ac, "surfaces/нет/sections/0/chord", 1));
    CHECK_THROWS(setAircraftParameter(ac, "surfaces/stab/sections", 1));
}

// Потоки расчёта начинают с чистыми старшими половинами YMM, даже если вызывающий поток (GUI) их испачкал:
// иначе SSE-код физики платит штраф перехода SSE<->AVX (GUI: замедление около 5 раз, PR 24).
TEST(engine_clears_upper_ymm) {
    if (!geom::canInspectVectorState()) {
        std::printf("  (пропуск: процессор не даёт проверить XINUSE)\n");
        return;
    }
    if (!geom::dirtyUpperVectorStateForTest()) {
        std::printf("  (пропуск: в этой сборке нельзя испачкать YMM из теста, MSVC ставит vzeroupper сам)\n");
        return;
    }
    CHECK(geom::upperVectorStateDirty());
    geom::clearUpperVectorState();
    CHECK(!geom::upperVectorStateDirty());
    auto eng = createEngine(testRegistry());
    Aircraft ac = conventionalPlane();
    RunCase rc;
    rc.id = "ymm";
    rc.solverId = "ymm_probe";
    rc.base.airspeed = 20;
    rc.sweeps = {{Sweep::Param::Alpha, "", 0, 7, 1}};
    for (const char* th : {"1", "4"}) {
        rc.options["threads"] = th;
        geom::dirtyUpperVectorStateForTest();
        CaseResult r = eng->runBlocking(ac, rc);
        CHECK(r.points.size() == 8);
        double dirty = 0;
        for (const auto& p : r.points) dirty += p.scalars.count("ymm_dirty") ? p.scalars.at("ymm_dirty") : 1;
        CHECK_NEAR(dirty, 0, 0);
    }
    // асинхронный run: свой поток задачи
    std::mutex mu;
    std::condition_variable cv;
    bool fin = false;
    double dirty = -1;
    JobEvents ev;
    ev.onFinished = [&](JobId, const CaseResult& r) {
        double d = 0;
        for (const auto& p : r.points) d += p.scalars.count("ymm_dirty") ? p.scalars.at("ymm_dirty") : 1;
        std::lock_guard lk(mu);
        dirty = d;
        fin = true;
        cv.notify_all();
    };
    rc.options["threads"] = "1";
    geom::dirtyUpperVectorStateForTest();
    eng->run(ac, rc, ev);
    std::unique_lock lk(mu);
    CHECK(cv.wait_for(lk, std::chrono::seconds(30), [&] { return fin; }));
    CHECK_NEAR(dirty, 0, 0);
}

TEST(engine_run_blocking_parallel) {
    auto eng = createEngine(testRegistry());
    Aircraft ac = conventionalPlane();
    RunCase rc;
    rc.id = "a";
    rc.solverId = "plate";
    rc.base.airspeed = 20;
    rc.sweeps = {{Sweep::Param::Alpha, "", -4, 14, 1}};
    rc.options["threads"] = "4";
    CaseResult r = eng->runBlocking(ac, rc);
    CHECK(r.status == Status::Ok);
    CHECK(r.points.size() == 19);
    bool order = true;
    for (size_t i = 0; i < r.points.size(); ++i) {
        if (std::fabs(r.points[i].condition.alphaDeg - (-4.0 + double(i))) > 1e-12) order = false;
        CHECK_NEAR(r.points[i].coeffs.CL, 2 * kPi * deg2rad(-4.0 + double(i)), 1e-12);
    }
    CHECK(order);   // порядок точек — порядок серии, независимо от потоков
    // Замечания точек слиты в кейс без повторов: stall_margin_low при α = 13 и 14 -> одно, худшее
    int stall = 0;
    for (const auto& f : r.findings)
        if (f.code == "stall_margin_low") { ++stall; CHECK_NEAR(f.value, 14, 0); CHECK(f.where == "case:a"); }
    CHECK(stall == 1);
    // non-thread-safe решатель — тоже верно
    rc.solverId = "plate_nts";
    CaseResult r2 = eng->runBlocking(ac, rc);
    CHECK(r2.points.size() == 19);
    CHECK_NEAR(r2.points[18].coeffs.CL, r.points[18].coeffs.CL, 0);
    // Геометрическая серия доходит до решателя
    rc.solverId = "plate";
    rc.sweeps = {{Sweep::Param::Geometry, "surfaces/main/sections/0/chord", 0.2, 0.3, 0.05}};
    CaseResult r3 = eng->runBlocking(ac, rc);
    CHECK(r3.points.size() == 3);
    CHECK_NEAR(r3.points[2].scalars.at("chord0_m"), 0.3, 1e-12);
}

TEST(engine_errors_and_exceptions) {
    auto eng = createEngine(testRegistry());
    Aircraft ac = conventionalPlane();
    RunCase rc;
    rc.id = "e";
    rc.solverId = "нет_такого";
    CaseResult r = eng->runBlocking(ac, rc);
    CHECK(r.status == Status::Unsupported);
    CHECK(!r.messages.empty() && r.messages.back().text.find("plate") != std::string::npos);  // список доступных
    rc.solverId = "throws";
    rc.sweeps = {{Sweep::Param::Alpha, "", 0, 10, 5}};
    r = eng->runBlocking(ac, rc);
    CHECK(r.status == Status::Ok);   // 2 из 3 точек посчитаны
    CHECK(r.points[1].status == Status::Error);
    CHECK(r.points[1].messages.at(0).text.find("тестовое исключение") != std::string::npos);
    CHECK_NEAR(r.points[1].condition.alphaDeg, 5, 0);
    CHECK(r.points[0].status == Status::Ok);
    // неверная геометрия
    Aircraft bad = ac;
    bad.surfaces[0].sections[0].chord = 0;
    rc.solverId = "plate";
    r = eng->runBlocking(bad, rc);
    CHECK(r.status == Status::InvalidInput);
    CHECK(r.points.empty());
    // неверная серия
    rc.sweeps = {{Sweep::Param::Alpha, "", 0, 10, 0}};
    r = eng->runBlocking(ac, rc);
    CHECK(r.status == Status::InvalidInput);
    // trim без решателя trim — предупреждение, счёт идёт
    rc.sweeps.clear();
    rc.trim = true;
    r = eng->runBlocking(ac, rc);
    CHECK(r.status == Status::Ok);
    CHECK(r.solverId == "plate");
    CHECK(!r.messages.empty());
}

TEST(engine_async_cancel_events) {
    auto eng = createEngine(testRegistry());
    Aircraft ac = conventionalPlane();
    RunCase rc;
    rc.id = "slow";
    rc.solverId = "slow";
    rc.sweeps = {{Sweep::Param::Alpha, "", 0, 40, 1}};  // 41 точка по 0.2 с
    rc.options["threads"] = "2";
    std::mutex mu;
    std::condition_variable cv;
    bool finished = false;
    CaseResult fin;
    std::atomic<int> points{0}, progress{0};
    double lastFrac = 0;
    bool monotone = true;
    JobEvents ev;
    ev.onPoint = [&](JobId, const PointResult&) { ++points; };
    ev.onProgress = [&](JobId, double f, const std::string&) {
        ++progress;
        std::lock_guard lk(mu);
        if (f < 0 || f > 1 || f < lastFrac) monotone = false;   // в [0, 1] и не убывает
        lastFrac = f;
    };
    ev.onFinished = [&](JobId, const CaseResult& r) {
        std::lock_guard lk(mu);
        fin = r;
        finished = true;
        cv.notify_all();
    };
    JobId id = eng->run(ac, rc, ev);
    CHECK(id > 0);
    std::this_thread::sleep_for(std::chrono::milliseconds(500));
    auto t0 = std::chrono::steady_clock::now();
    eng->cancel(id);
    {
        std::unique_lock lk(mu);
        cv.wait_for(lk, std::chrono::seconds(10), [&] { return finished; });
    }
    double stopSec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    CHECK(finished);
    CHECK(fin.status == Status::Cancelled);
    CHECK(fin.points.size() == 41);
    CHECK(stopSec < 0.5);   // отмена быстрая (решатель проверяет флаг каждые 10 мс)
    int cancelled = 0;
    for (const auto& p : fin.points) if (p.status == Status::Cancelled) ++cancelled;
    CHECK(cancelled > 20);
    CHECK(points.load() > 0);
    CHECK(progress.load() > 0);
    CHECK(monotone);
    // второй запуск после отмены, до конца
    rc.sweeps = {{Sweep::Param::Alpha, "", 0, 3, 1}};
    { std::lock_guard lk(mu); finished = false; lastFrac = 0; }   // новое задание — прогресс снова с 0
    JobId id2 = eng->run(ac, rc, ev);
    CHECK(id2 != id);
    {
        std::unique_lock lk(mu);
        cv.wait_for(lk, std::chrono::seconds(10), [&] { return finished; });
    }
    CHECK(finished);
    CHECK(fin.status == Status::Ok);
    CHECK(fin.points.size() == 4);
    CHECK_NEAR(lastFrac, 1.0, 1e-12);
    CHECK(monotone);
    // Гонка прогресса (проверка: 0.75 после 1.0): много быстрых точек в 8 потоках, прогресс не убывает
    for (int rep = 0; rep < 30; ++rep) {
        RunCase fast = rc;
        fast.solverId = "plate";
        fast.sweeps = {{Sweep::Param::Alpha, "", 0, 63, 1}};
        fast.options["threads"] = "8";
        { std::lock_guard lk(mu); finished = false; lastFrac = 0; }
        eng->run(ac, fast, ev);
        std::unique_lock lk(mu);
        cv.wait_for(lk, std::chrono::seconds(10), [&] { return finished; });
        CHECK(finished);
        CHECK_NEAR(lastFrac, 1.0, 1e-12);
    }
    CHECK(monotone);
    // разрушение движка с работающим заданием не виснет и не падает
    rc.sweeps = {{Sweep::Param::Alpha, "", 0, 100, 1}};
    eng->run(ac, rc, {});
    eng.reset();
    CHECK(true);
}

TEST(engine_export_csv_vtk_avl) {
    auto eng = createEngine(testRegistry());
    Aircraft ac = conventionalPlane();
    RunCase rc;
    rc.id = "csv";
    rc.solverId = "plate";
    rc.base.airspeed = 15;
    rc.base.label = "крейсер, 15 м/с";
    rc.base.controlsDeg["elev"] = -2;
    rc.sweeps = {{Sweep::Param::Alpha, "", 0, 4, 2}};
    CaseResult r = eng->runBlocking(ac, rc);
    fs::path csv = tmp() / "out" / "c.csv";
    eng->exportCsv(r, csv.string());
    std::string t = slurp(csv);
    std::istringstream in(t);
    std::string header, row1;
    std::getline(in, header);
    std::getline(in, row1);
    CHECK(header.find("alpha_deg") != std::string::npos);
    CHECK(header.find("ctrl_elev_deg") != std::string::npos);
    CHECK(header.find("CLa_rad") != std::string::npos);
    CHECK(header.find("chord0_m") != std::string::npos);
    CHECK(row1.find("\"крейсер, 15 м/с, α=0°\"") != std::string::npos);   // запятая в метке — в кавычках
    auto h = csvHeader(r);
    auto rows = csvRows(r);
    CHECK(rows.size() == 3);
    for (const auto& rw : rows) CHECK(rw.size() == h.size());
    size_t iCL = size_t(std::find(h.begin(), h.end(), "CL") - h.begin());
    CHECK_NEAR(std::stod(rows[2][iCL]), 2 * kPi * deg2rad(4), 1e-7);
    // VTK-пакет точки
    PointResult pr = r.points[1];
    geom::VortexLattice lat = geom::buildLattice(ac);
    FieldMesh fm = geom::toFieldMesh(lat.toSurfaceMesh(), "lattice");
    fm.cellScalars["dCp"] = std::vector<double>(fm.cells.size(), 0.5);
    pr.fields = {fm};
    pr.lines = {{"wake", {{0, 0, 0}, {1, 0, 0}}, {}}};
    pr.spanLoads = {{"main", {0.1, 0.2}, {0.25, 0.25}, {0.5, 0.6}, {}, {}, {}, {}, {}, {}, {}}};
    pr.polars = {{"NACA 2412", 3e5, 0, 9, {{0, 0.25, 0.01, -0.05, 0.5, 0.9}}, {0, 1}, {1, 0}}};
    fs::path vd = tmp() / "out" / "p1";
    eng->exportVtk(pr, vd.string());
    CHECK(fs::exists(vd / "lattice.vtu"));
    CHECK(fs::exists(vd / "fields.pvd"));
    CHECK(fs::exists(vd / "lines.vtp"));
    CHECK(fs::exists(vd / "spanload_main.csv"));
    CHECK(fs::exists(vd / "polar_NACA_2412_Re300000.csv"));
    CHECK(fs::exists(vd / "cp_NACA_2412_Re300000.csv"));
    CHECK(fs::exists(vd / "point.json"));
    auto back = geom::readVtu((vd / "lattice.vtu").string());
    CHECK(back.cells.size() == fm.cells.size());
    // AVL-экспорт другой схемы (вертикальный киль без зеркала, тело вращения)
    fs::path avl = tmp() / "out" / "conv.avl";
    eng->exportAvl(ac, avl.string());
    CHECK(fs::exists(tmp() / "out" / "conv.mass"));
    CHECK(fs::exists(tmp() / "out" / "conv_pod.dat"));
    Aircraft back2 = eng->importGeometry(avl.string());
    CHECK_NEAR(latticeDiff(ac, back2), 0, 1e-9);
    CHECK(back2.masses.size() == ac.masses.size());
    CHECK_THROWS(eng->importGeometry((tmp() / "out" / "нет.avl").string()));
    CHECK_THROWS(eng->importGeometry(csv.string()));
}

TEST(engine_save_results_findings) {
    auto eng = createEngine(testRegistry());
    Project p;
    p.aircraft = conventionalPlane();
    RunCase rc;
    rc.id = "cr";
    rc.solverId = "plate";
    rc.base.airspeed = 15;
    rc.sweeps = {{Sweep::Param::Alpha, "", 0, 14, 2}, {Sweep::Param::Beta, "", -2, 0, 2}};
    p.cases = {rc};
    CaseResult r = eng->runBlocking(p.aircraft, rc);
    p.results = {r};
    fs::path f = tmp() / "proj" / "x.vtol.json";
    fs::create_directories(f.parent_path());
    eng->saveProject(p, f.string());
    CHECK(fs::exists(tmp() / "proj" / "x.results" / "cr" / "result.json"));
    CHECK(fs::exists(tmp() / "proj" / "x.results" / "findings.csv"));
    Project q = eng->loadProject(f.string());
    CHECK(q.results.size() == 1);
    CHECK(q.results[0].points.size() == r.points.size());
    CHECK_NEAR(q.results[0].points[3].coeffs.CL, r.points[3].coeffs.CL, 0);
    CHECK(q.results[0].points[3].derivatives.has_value());
    CHECK(q.results[0].findings.size() == r.findings.size());
    auto fs2 = eng->reviewDesign(q.aircraft, q.results);
    // Ожидаем: cnb_negative (β < 0) Critical, static_margin_low (α > 10) Warning, stall_margin_low Warning
    std::set<std::string> codes;
    for (const auto& x : fs2) codes.insert(x.code);
    CHECK(codes.count("cnb_negative"));
    CHECK(codes.count("static_margin_low"));
    CHECK(codes.count("stall_margin_low"));
    CHECK(!fs2.empty() && fs2.front().severity == DesignFinding::Severity::Critical);   // сортировка
    for (size_t i = 1; i < fs2.size(); ++i) CHECK(int(fs2[i - 1].severity) >= int(fs2[i].severity));
    std::string csv = slurp(tmp() / "proj" / "x.results" / "findings.csv");
    CHECK(csv.rfind("severity,code,category,where,value,threshold,unit,text,suggestion", 0) == 0);
    // Пороги из designChecks проекта
    Json doc = Json::loadFile(f.string());
    doc["designChecks"]["staticMarginMin"] = 0.15;
    doc.saveFile(f.string());
    q = eng->loadProject(f.string());
    auto fs3 = eng->reviewDesign(q.aircraft, q.results);
    double thr = 0;
    for (const auto& x : fs3) if (x.code == "static_margin_low") thr = x.threshold;
    CHECK_NEAR(thr, 0.15, 0);   // теперь и 0.12 ниже порога
}

TEST(other_schemes_geometry_and_mass) {
    auto eng = createEngine(testRegistry());
    // Классическая схема: киль без зеркала, вертикальный — нормаль вдоль ±y
    Aircraft c = conventionalPlane();
    CHECK(eng->validate(c).empty());
    auto lat = geom::buildLattice(c);
    int fin = 0;
    for (const auto& pnl : lat.panels)
        if (pnl.surface == 2) { ++fin; CHECK(std::fabs(pnl.normal.y) > 0.9); }
    CHECK(fin > 0);
    std::vector<double> defl;
    FlightCondition fc;
    fc.controlsDeg = {{"flap", 30}, {"ail", 5}};
    geom::buildLattice(c, fc, {}, &defl);
    double maxD = *std::max_element(defl.begin(), defl.end());
    CHECK_NEAR(maxD, 30, 1e-12);     // закрылок не складывается с элероном (разные eta)
    auto skin = geom::buildAircraftSkin(c, fc);
    CHECK(skin.faces.size() > 100);
    CHECK(skin.groupNames.size() >= 4);
    MassProperties mp = eng->massProperties(c, fc);
    CHECK_NEAR(mp.mass, 1.5, 1e-12);
    CHECK_NEAR(mp.cg.x, (0.2 * 0 + 0.5 * 0.25 + 0.8 * 0.4) / 1.5, 1e-12);
    // Tilt-wing: крыло поворачивается целиком по controlsDeg["wing_tilt"]
    Aircraft t = tiltWing();
    CHECK(eng->validate(t).empty());
    FlightCondition hover;
    hover.controlsDeg["wing_tilt"] = 90;
    for (const auto& r : t.rotors) hover.rotors[r.id].tiltDeg = 90;
    auto lt = geom::buildLattice(t, hover);
    for (const auto& pnl : lt.panels) CHECK(pnl.normal.x > 0.99);   // нормаль z -> +x при повороте на 90° вокруг +y
    FlightCondition over;
    over.controlsDeg["wing_tilt"] = 120;   // упор maxDeg = 95
    auto lo = geom::buildLattice(t, over);
    CHECK_NEAR(lo.panels[0].normal.x, std::sin(deg2rad(95)), 1e-9);
    // гондола с tiltWithRotor и масса rotor:/surface: поворачиваются
    MassProperties m0 = simpleMassProperties(t, {}), m90 = simpleMassProperties(t, hover);
    {   // Проверка №1, п. 9: угол ротора ограничен tiltMaxDeg (95), как в bodyPose
        FlightCondition o = hover;
        for (const auto& r : t.rotors) o.rotors[r.id].tiltDeg = 130;
        FlightCondition lim = hover;
        for (const auto& r : t.rotors) lim.rotors[r.id].tiltDeg = 95;
        o.controlsDeg["wing_tilt"] = lim.controlsDeg["wing_tilt"] = 90;
        MassProperties mo = simpleMassProperties(t, o), ml = simpleMassProperties(t, lim);
        CHECK_NEAR(mo.cg.x, ml.cg.x, 1e-12);
        CHECK_NEAR(mo.cg.z, ml.cg.z, 1e-12);
        geom::Transform Tb = geom::bodyPose(t.bodies[0], t, o), Tm = geom::rotorTransform(t.rotors[0], o);
        CHECK_NEAR(Tb.apply({0.2, 0.4, 0}).z, Tm.apply({0.2, 0.4, 0}).z, 1e-15);
        CHECK_NEAR(geom::rotorTiltDeg(t.rotors[0], o), 95, 0);
    }
    {   // Проверка №1, п. 9: собственный тензор массы на стойке шасси поворачивается при выпуске
        Aircraft g;
        MassItem w{"колесо", 0.2, 1, {0, 0, -0.1}, "gear", "gear:0,0,0:1,0,0", Mat3{}};
        (*w.inertiaOwn)[0][0] = 1; (*w.inertiaOwn)[1][1] = 2; (*w.inertiaOwn)[2][2] = 3;
        g.masses = {w};
        FlightCondition up;
        up.controlsDeg["gear"] = 90;   // поворот на 90° вокруг x: y <-> z
        MassProperties a = simpleMassProperties(g, {}), b = simpleMassProperties(g, up);
        CHECK_NEAR(a.inertia[1][1], 2, 1e-12);
        CHECK_NEAR(b.inertia[0][0], 1, 1e-12);
        CHECK_NEAR(b.inertia[1][1], 3, 1e-12);
        CHECK_NEAR(b.inertia[2][2], 2, 1e-12);
        CHECK_NEAR(b.inertia[1][2], 0, 1e-12);
        CHECK_NEAR(b.cg.y, 0.1, 1e-12);   // (0,0,-0.1) повёрнута на +90° вокруг +x -> (0, 0.1, 0)
        CHECK_NEAR(b.cg.z, 0, 1e-12);
    }
    CHECK_NEAR(m0.mass, m90.mass, 1e-15);
    CHECK_NEAR(m0.cg.z, 0, 1e-15);
    // мотор (0.25 впереди оси 0.5 на 0.25) -> z = +0.25; крыло (0.55, за осью на 0.05) -> z = −0.05
    double zExp = (0.15 * 0.25 + 1.0 * -0.05) / 1.15;
    CHECK_NEAR(m90.cg.z, zExp, 1e-12);
    {
        geom::Transform T = geom::bodyPose(t.bodies[0], t, hover);
        geom::Vec3 nose = T.apply({0.2, 0.4, 0});
        CHECK_NEAR(nose.z, 0.3, 1e-12);   // точка в 0.3 впереди оси (0.5) поднялась на 0.3
    }
    // ротор неподвижный (tiltMin == tiltMax) у классики
    auto pose = geom::rotorPose(c.rotors[0], 0);
    CHECK_NEAR(pose.thrustAxis.x, -1, 1e-12);
    // нет ни одного id tilt-tri в данных этих схем, и движок их считает
    RunCase rc;
    rc.id = "tw";
    rc.solverId = "plate";
    rc.base = hover;
    rc.base.airspeed = 5;
    rc.sweeps = {{Sweep::Param::Control, "wing_tilt", 0, 90, 30}};
    CaseResult r = eng->runBlocking(t, rc);
    CHECK(r.status == Status::Ok);
    CHECK(r.points.size() == 4);
    CHECK_NEAR(r.points[3].condition.controlsDeg.at("wing_tilt"), 90, 0);
}

TEST(project_polars_v05) {
    fs::path dir = tmp() / "polars";
    fs::create_directories(dir / "polars");
    std::ofstream(dir / "polars" / "n4412_re4e5.pol", std::ios::binary) <<
        " Calculated polar for: NACA 4412\n Mach =   0.000     Re =     0.400 e 6     Ncrit =   9.000\n\n"
        "  alpha    CL        CD       CDp       CM     Top_Xtr  Bot_Xtr\n"
        " ------ -------- --------- --------- -------- -------- --------\n"
        "   4.000   0.9100   0.00900   0.00330  -0.1020   0.4500   1.0000\n"
        "   0.000   0.4800   0.00720   0.00210  -0.1050   0.6500   1.0000\n";
    fs::path p = dir / "pl.vtol.json";
    std::ofstream(p, std::ios::binary) << R"({"format":"vtol-project","formatVersion":"0.2","units":{"length":"m"},
      "aircraft":{"name":"t","refArea":0.95,"refChord":0.322,"refSpan":3,"refPoint":[0.79,0,0.13],
        "surfaces":[{"id":"w","sections":[
          {"leadingEdge":[0.7,0,0],"chord":0.384,"airfoil":{"name":"NACA 4412","polars":[
             {"file":"polars/n4412_re4e5.pol","format":"xfoil","source":"XFOIL 6.99","_note":"мой комментарий"},
             {"Re":2e5,"Mach":0,"source":"NACA TR-824","rows":[[2,0.7,0.011,-0.1],[0,0.5,0.01,-0.1]]}]}},
          {"leadingEdge":[0.73,1.5,0],"chord":0.25,"airfoil":{"name":"NACA 4412"}}]}]},
      "cases":[]})";
    auto d = loadProjectDocument(p.string());
    const auto& pol = d.project.aircraft.surfaces[0].sections[0].airfoil.polars;
    CHECK(pol.size() == 2);
    CHECK(fs::path(pol[0].file).is_absolute());
    CHECK(pol[0].rows.size() == 2);
    CHECK_NEAR(pol[0].rows[0][0], 0, 0);           // отсортировано
    CHECK_NEAR(pol[0].rows[1][3], -0.102, 1e-12);
    CHECK_NEAR(pol[0].Re, 4e5, 1e-6);               // из шапки .pol
    CHECK_NEAR(pol[0].nCrit, 9, 0);
    CHECK(pol[0].source == "XFOIL 6.99");
    CHECK_NEAR(pol[1].Re, 2e5, 0);
    CHECK_NEAR(pol[1].nCrit, 9, 0);                 // умолчание контракта
    CHECK_NEAR(pol[1].rows[0][0], 0, 0);
    CHECK(d.project.aircraft.surfaces[0].sections[1].airfoil.polars.empty());
    auto eng = createEngine(testRegistry());
    auto v = eng->validate(d.project.aircraft);
    CHECK(std::none_of(v.begin(), v.end(), [](const std::string& x) { return x.find("поляра") != std::string::npos; }));

    // сохранение: у поляры с файлом — относительный file и без rows; у встроенной — rows; комментарий цел
    saveProjectDocument(d.project, p.string(), d.doc);
    Json s = Json::loadFile(p.string());
    const Json& sp = s.at("aircraft").at("surfaces")[0].at("sections")[0].at("airfoil").at("polars");
    CHECK(sp[0].at("file").asString() == "polars/n4412_re4e5.pol");
    CHECK(!sp[0].contains("rows"));
    CHECK(sp[0].at("_note").asString() == "мой комментарий");
    CHECK_NEAR(sp[0].at("Re").asNumber(), 4e5, 1e-6);
    CHECK(sp[1].at("rows").size() == 2);
    CHECK(!sp[1].contains("file"));
    std::string first = slurp(p);
    auto d2 = loadProjectDocument(p.string());
    saveProjectDocument(d2.project, p.string(), d2.doc);
    CHECK(slurp(p) == first);                       // повторное сохранение побайтно то же

    // файл убрали в памяти, строки оставили -> в документе rows, ключа file нет
    Project pr = d2.project;
    pr.aircraft.surfaces[0].sections[0].airfoil.polars[0].file.clear();
    saveProjectDocument(pr, p.string(), d2.doc);
    Json s2 = Json::loadFile(p.string());
    const Json& q0 = s2.at("aircraft").at("surfaces")[0].at("sections")[0].at("airfoil").at("polars")[0];
    CHECK(!q0.contains("file"));
    CHECK(q0.at("rows").size() == 2);
    auto d3 = loadProjectDocument(p.string());
    CHECK(d3.project.aircraft.surfaces[0].sections[0].airfoil.polars[0].rows.size() == 2);
    // и обратно: снова файл -> старые rows из документа убираются
    pr.aircraft.surfaces[0].sections[0].airfoil.polars[0].file = (dir / "polars" / "n4412_re4e5.pol").string();
    saveProjectDocument(pr, p.string(), d3.doc);
    Json s3 = Json::loadFile(p.string());
    const Json& r0 = s3.at("aircraft").at("surfaces")[0].at("sections")[0].at("airfoil").at("polars")[0];
    CHECK(r0.contains("file") && !r0.contains("rows"));

    // ошибки: Re в проекте не совпадает с файлом; нет файла; нет ни file, ни rows; неизвестный format
    auto expectErr = [&](const std::string& polarJson, const std::string& must) {
        fs::path b = dir / "bad.vtol.json";
        std::ofstream(b, std::ios::binary) << R"({"format":"vtol-project","formatVersion":"0.2","aircraft":{"name":"t","refArea":1,"refChord":1,"refSpan":1,
          "surfaces":[{"id":"w","sections":[{"leadingEdge":[0,0,0],"chord":1,"airfoil":{"name":"NACA 0012","polars":[)" << polarJson
          << R"(]}},{"leadingEdge":[0,1,0],"chord":1,"airfoil":{"name":"NACA 0012"}}]}]}})";
        std::string what;
        try { loadProjectDocument(b.string()); } catch (const std::exception& e) { what = e.what(); }
        CHECK(what.find(must) != std::string::npos);
        if (what.find(must) == std::string::npos) std::printf("    сообщение: %s\n", what.c_str());
    };
    expectErr(R"({"file":"polars/n4412_re4e5.pol","Re":3e5})", "не совпадает");
    expectErr(R"({"file":"polars/нет.pol"})", "не открыть");
    expectErr(R"({"Re":1e5})", "нет ни file, ни rows");
    expectErr(R"({"file":"polars/n4412_re4e5.pol","format":"dat"})", "format");
    expectErr(R"({"Re":1e5,"rows":[[0,0.1,0.01]]})", "rows[0]");

    // validate: без Re и два одинаковых Re
    Aircraft a = d.project.aircraft;
    auto& pa = a.surfaces[0].sections[0].airfoil.polars;
    pa[1].Re = 0;
    pa.push_back(pa[0]);
    v = eng->validate(a);
    auto has = [&](const std::string& x) { return std::any_of(v.begin(), v.end(), [&](const std::string& m) { return m.find(x) != std::string::npos; }); };
    CHECK(has("Re не задан"));
    CHECK(has("неоднозначно"));
}

TEST(validate_messages) {
    auto eng = createEngine(testRegistry());
    Aircraft a = tiltWing();
    a.rotors[1].id = a.rotors[0].id;              // дубль id
    a.rotors[2].coaxialWith = "нет";
    a.rotors[0].mountedOn = "нет-крыла";
    a.rotors[1].mountedSide = 2;
    a.rotors[2].inertiaKgM2 = -1e-3;
    {
        StructuralMaterial bad;
        bad.id = "al";  // E и G не заданы
        a.materials = {bad, bad};
        SurfaceStructure ss;
        StructuralMember t1;
        t1.kind = StructuralMember::Kind::Tube; t1.material = "нет-материала"; t1.sStart = 1; t1.sEnd = 0.5;
        t1.outerDiameter = 0.02; t1.wall = 0.015;
        StructuralMember ex;
        ex.kind = StructuralMember::Kind::Explicit; ex.sStart = 0; ex.sEnd = 1;  // EI, GJ = 0
        StructuralMember sk;
        sk.kind = StructuralMember::Kind::Skin; sk.material = "al"; sk.sStart = 0; sk.sEnd = 1; sk.wall = 1e-3;
        sk.xcFront = 0.7; sk.xcRear = 0.2;
        ss.members = {t1, ex, sk};
        a.surfaces[0].structure = ss;
    }
    a.rotors[3].ducted = true;                    // без ductChord
    a.bodies[0].tiltWithRotor = "нет";
    a.masses[1].attachedTo = "surface:нет";
    a.surfaces[0].controls = {{"x", 1.2, 0.5, 0.2, -5, 5, 0, 0}};
    auto e = eng->validate(a);
    auto has = [&](const std::string& s) { return std::any_of(e.begin(), e.end(), [&](const std::string& x) { return x.find(s) != std::string::npos; }); };
    CHECK(has("повторяющийся id"));
    CHECK(has("coaxialWith"));
    CHECK(has("mountedOn"));
    CHECK(has("mountedSide"));
    CHECK(has("inertiaKgM2"));
    CHECK(has("материал \"al\": повторяющийся id"));
    CHECK(has("E должен быть > 0"));
    CHECK(has("нет такого материала"));
    CHECK(has("sStart < sEnd"));
    CHECK(has("wall ≤ outerDiameter/2"));
    CHECK(has("EI должна быть > 0"));
    CHECK(has("GJ должна быть > 0"));
    CHECK(has("xcFront < xcRear"));
    CHECK(has("ductChord"));
    CHECK(has("tiltWithRotor"));
    CHECK(has("нет такой поверхности"));
    CHECK(has("hingeChordFrac"));
    CHECK(has("диапазон eta"));
    CHECK(has("gainSym и gainAnti"));
}

int main() {
    for (auto& [name, fn] : tests()) {
        int before = g_fail;
        std::printf("[ RUN  ] %s\n", name);
        try {
            fn();
        } catch (const std::exception& e) {
            ++g_fail;
            std::printf("  FAIL исключение: %s\n", e.what());
        }
        std::printf("[ %s ] %s\n", g_fail == before ? " OK " : "FAIL", name);
    }
    std::printf("\n%d проверок, %d провалов\n", g_checks, g_fail);
    return g_fail == 0 ? 0 : 1;
}
