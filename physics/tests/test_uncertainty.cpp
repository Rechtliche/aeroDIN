// Тесты модуля uncertainty: перенос разброса на функциях с известным ответом, параметры по пути,
// поляры с погрешностью метода, вторая схема (обычный самолёт), tilt-tri против ручной формулы V_H.
#include <chrono>
#include <cmath>
#include <cstdio>
#include <map>
#include <memory>
#include <stdexcept>

#include "vtol/physics/bemt.hpp"
#include "vtol/physics/electric.hpp"
#include "vtol/physics/uncertainty.hpp"
#include "vtol/solver.hpp"

#include "support/check.hpp"
#include "support/project_json.hpp"

namespace T = vtol::test;
using namespace vtol;
using namespace vtol::physics;

namespace {

class Registry final : public SolverRegistry {
public:
    void add(const SolverInfo& i, SolverFactory f) override { m_[i.id] = std::move(f); }
    void setAirfoilAnalyzer(std::shared_ptr<IAirfoilAnalyzer> a) override { a_ = std::move(a); }
    std::shared_ptr<IAirfoilAnalyzer> airfoilAnalyzer() const override { return a_; }
    std::vector<SolverInfo> list() const override { return {}; }
    std::unique_ptr<ISolver> create(const std::string& id) const override {
        auto it = m_.find(id);
        return it == m_.end() ? nullptr : it->second();
    }

private:
    std::map<std::string, SolverFactory> m_;
    std::shared_ptr<IAirfoilAnalyzer> a_;
};

Registry& registry() {
    static Registry r = [] {
        Registry x;
        registerSolvers(x);
        registerUncertainty(x);
        return x;
    }();
    return r;
}

PointResult run(const std::string& id, const Aircraft& ac, const FlightCondition& fc, const std::map<std::string, std::string>& o) {
    auto s = registry().create(id);
    if (!s) throw std::runtime_error("нет решателя " + id);
    ProgressSink sink;
    return s->solvePoint(ac, fc, o, sink);
}

double scalar(const PointResult& pr, const std::string& k) {
    auto it = pr.scalars.find(k);
    return it == pr.scalars.end() ? std::nan("") : it->second;
}

bool hasFinding(const PointResult& pr, const std::string& code) {
    for (const auto& f : pr.findings)
        if (f.code == code) return true;
    return false;
}

void printMessages(const PointResult& pr) {
    for (const auto& m : pr.messages) std::printf("   [%d] %s\n", static_cast<int>(m.level), m.text.c_str());
}

UncertainInput normal(const std::string& n, double nom, double sd) {
    UncertainInput u;
    u.name = n;
    u.nominal = u.mean = nom;
    u.sd = sd;
    return u;
}
UncertainInput uniform(const std::string& n, double nom, double lo, double hi) {
    UncertainInput u;
    u.name = n;
    u.dist = UncertainInput::Dist::Uniform;
    u.nominal = nom;
    u.lo = lo;
    u.hi = hi;
    return u;
}

// ---------------------------------------------------------------------------------------------
void testLinearExact() {
    VT_SECTION("Линейная функция: точные производные и линейный перенос");
    // Q = 3 x0 − 2 x1 + 0.5 x2 + 7;  R = x0²  (центральная разность точна и для квадрата)
    auto model = [](const std::vector<double>& x) {
        return UncertaintyOutputs{{"Q", 3 * x[0] - 2 * x[1] + 0.5 * x[2] + 7}, {"R", x[0] * x[0]}};
    };
    std::vector<UncertainInput> in{normal("x0", 1.0, 0.1), normal("x1", 2.0, 0.3), uniform("x2", 1.0, 0.0, 4.0)};
    PropagationOptions po;
    PropagationResult r = propagate(model, in, po);
    const auto& q = r.q.at("Q");
    T::near("dQ/dx0 = 3", q.dQdx[0], 3, 1e-9);
    T::near("dQ/dx1 = −2", q.dQdx[1], -2, 1e-9);
    T::near("dQ/dx2 = 0.5", q.dQdx[2], 0.5, 1e-9);
    T::near("dR/dx0 = 2·x0 (центральная разность точна для квадрата)", r.q.at("R").dQdx[0], 2, 1e-9);
    T::near("номинал Q = 3 − 4 + 0.5 + 7", q.nominal, 6.5, 1e-12);
    // среднее: x2 равномерно на [0, 4], среднее 2 (номинал 1) → +0.5
    T::near("среднее Q с учётом смещения равномерного входа", q.mean, 7.0, 1e-9);
    const double sd = std::sqrt(std::pow(3 * 0.1, 2) + std::pow(2 * 0.3, 2) + std::pow(0.5 * 4 / std::sqrt(12.0), 2));
    T::rel("σ(Q) = √Σ(a_i σ_i)²", q.sd, sd, 1e-9);
    // только нормальные входы — квантили нормальные точно
    std::vector<UncertainInput> inN{normal("x0", 1.0, 0.1), normal("x1", 2.0, 0.3), normal("x2", 1.0, 0.5)};
    PropagationResult rn = propagate(model, inN, po);
    const double sdN = std::sqrt(0.09 + 0.36 + 0.0625);
    T::rel("нормальные входы: p95 = среднее + 1.645 σ", rn.q.at("Q").p95, 6.5 + 1.6448536269514722 * sdN, 1e-9);
    // один равномерный вход: квантили равномерного, а не нормального распределения
    auto lin2 = [](const std::vector<double>& x) { return UncertaintyOutputs{{"Q", 0.5 * x[0]}, {"S", x[0] * x[0]}}; };
    PropagationResult ru = propagate(lin2, {uniform("u", 1.0, 0.0, 4.0)}, po);
    T::near("равномерный U[0, 4]: p05 = 0.5·0.2 (не нормальное 1 − 1.645·0.577)", ru.q.at("Q").p05, 0.1, 0.01);
    T::near("равномерный U[0, 4]: p95 = 0.5·3.8", ru.q.at("Q").p95, 1.9, 0.01);
    // среднее нелинейной величины: расчёт в среднем входа, а не экстраполяция из номинала
    T::near("S = u²: среднее = S(E[u]) = 4, расчётом в E[u] (экстраполяция из номинала дала бы 3; точное E[u²] = 5.33 — только mc)", ru.q.at("S").mean, 4.0, 1e-12);
    double share = 0;
    for (double s : q.varShare) share += s;
    T::near("доли дисперсии в сумме 1", share, 1, 1e-12);
    T::rel("доля x1 = (2·0.3)²/σ²", q.varShare[1], 0.36 / (sd * sd), 1e-9);
    T::truth("расчётов 2N+1 + 1 (среднее смещённого x2) = 8", r.evaluations == 8);
}

void testNoiseStep() {
    VT_SECTION("Шумная величина: автоматический шаг (≥ 60 σ шума), оценка погрешности производной (95 %), линейность");
    // P = 100·x + шум ±3 (детерминированный, как невязка балансировки); истинная производная 100
    auto noisy = [](const std::vector<double>& x) {
        return UncertaintyOutputs{{"P", 100 * x[0] + 3 * std::sin(1.0e4 * x[0] + 0.3)}, {"L", 2 * x[0]}};
    };
    PropagationOptions po;
    PropagationResult r0 = propagate(noisy, {normal("x", 1.0, 0.5)}, po);
    T::near("без опции noise: шаг 0,5σ = 0,25", r0.q.at("P").halfStep[0], 0.25, 1e-15);
    T::truth("без опции noise: оценки погрешности нет", std::isnan(r0.q.at("P").dQdxRelErr[0]));
    po.noise["P"] = 3;
    PropagationResult r = propagate(noisy, {normal("x", 1.0, 0.5)}, po);
    const auto& q = r.q.at("P");
    // ΔP на шаге 0,25 ≈ 50 < 180: шаг ×(180/|ΔP|)·1,1 ≈ 0,93 (предел 2σ = 1)
    T::near("шаг увеличен до 0,25·(60·3/|ΔP|)·1,1", q.halfStep[0], 0.25 * 180 / std::abs(r0.q.at("P").deltaQ[0]) * 1.1, 1e-12);
    T::truth("|ΔP| ≥ 60 шумов", std::abs(q.deltaQ[0]) >= 180);
    // МНК по 5 точкам (0, ±H/2, ±H): σ наклона = σ_шум/(√2,5·H); 95 % — 2σ заданного шума или 3,18σ измеренного
    T::truth("погрешность производной ≥ 2·3/(√2,5·H·|dP/dx|) (95 %, заданный шум)",
             q.dQdxRelErr[0] >= 2 * 3 / (std::sqrt(2.5) * q.halfStep[0] * std::abs(q.dQdx[0])) * (1 - 1e-12));
    T::truth("оценка ≤ 5 %", q.dQdxRelErr[0] <= 0.05);
    T::near("dP/dx = 100 в пределах худшего случая шума 2·3/|ΔP|", q.dQdx[0], 100, 100 * 6 / std::abs(q.deltaQ[0]));
    T::near("величина без шума (L) — шаг прежний", r.q.at("L").halfStep[0], 0.25, 1e-15);
    T::near("dL/dx = 2", r.q.at("L").dQdx[0], 2, 1e-12);
    T::truth("расчётов 3 + 4 (±H, ±H/2)", r.evaluations == 7);
    T::truth("линейная величина: замечания о нелинейности нет", r.notes.empty());
    // предел шага 2σ: при σ 0,1 нужен шаг ×20, а допустим 0,2 — погрешность остаётся > 5 % и видна в результате
    PropagationResult rc = propagate(noisy, {normal("x", 1.0, 0.1)}, po);
    T::near("шаг ограничен 2σ = 0,2", rc.q.at("P").halfStep[0], 0.2, 1e-15);
    T::truth("погрешность > 5 % видна", rc.q.at("P").dQdxRelErr[0] > 0.05);
    // нелинейность на шаге: P = 100·x³ в x = 0 (производная 0) → шаг 2σ; d(H) = 100·H², d(H/2) = 25·H²
    auto cubic = [](const std::vector<double>& x) {
        return UncertaintyOutputs{{"P", 100 * x[0] * x[0] * x[0] + 3 * std::sin(1.0e4 * x[0] + 0.3)}};
    };
    PropagationResult rn = propagate(cubic, {normal("x", 0.0, 0.5)}, po);
    bool nonlin = false;
    for (const auto& n : rn.notes) nonlin |= n.find("нелинейна") != std::string::npos;
    T::truth("кубическая величина: замечание «нелинейна на шаге»", nonlin);
}

void testMonteCarlo() {
    VT_SECTION("Монте-Карло: сумма независимых нормальных и равномерный вход");
    const std::vector<double> a{1.0, -2.0, 0.5, 3.0};
    const std::vector<double> s{0.2, 0.1, 1.0, 0.05};
    std::vector<UncertainInput> in;
    double var = 0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        in.push_back(normal("x" + std::to_string(i), 1.0 + i, s[i]));
        var += a[i] * a[i] * s[i] * s[i];
    }
    in.push_back(uniform("u", 0.5, 0.0, 1.0));
    auto model = [&a](const std::vector<double>& x) {
        double q = 0;
        for (std::size_t i = 0; i < a.size(); ++i) q += a[i] * x[i];
        return UncertaintyOutputs{{"Q", q}, {"U", x[4]}};
    };
    PropagationOptions po;
    po.method = "mc";
    po.samples = 4000;
    po.seed = 7;
    po.derivatives = false;
    PropagationResult r = propagate(model, in, po);
    const auto& q = r.q.at("Q");
    double mean = 0;
    for (std::size_t i = 0; i < a.size(); ++i) mean += a[i] * (1.0 + i);
    const double sd = std::sqrt(var);
    T::rel("σ(Q) Монте-Карло против формулы, N = 4000", q.sd, sd, 0.03);
    T::near("среднее Q (допуск 4σ/√N)", q.mean, mean, 4 * sd / std::sqrt(4000.0));
    T::rel("(p95 − p05)/2 = 1.645 σ", 0.5 * (q.p95 - q.p05), 1.6448536269514722 * sd, 0.03);
    const auto& u = r.q.at("U");
    T::rel("σ равномерного U[0, 1] = 1/√12", u.sd, 1 / std::sqrt(12.0), 0.03);
    T::near("p05 равномерного U[0, 1] = 0.05", u.p05, 0.05, 0.01);
    T::truth("все 4000 образцов посчитаны", q.samples == 4000);
    // воспроизводимость: то же зерно — та же выборка при любом числе потоков
    po.threads = 1;
    PropagationResult r1 = propagate(model, in, po);
    po.threads = 4;
    PropagationResult r4 = propagate(model, in, po);
    T::truth("то же зерно: 1 и 4 потока дают одно и то же", r1.q.at("Q").sd == r4.q.at("Q").sd && r1.q.at("Q").p05 == r4.q.at("Q").p05);
    T::truth("то же зерно: повтор даёт то же σ", r1.q.at("Q").sd == r.q.at("Q").sd);
    // сбой модели в части образцов не роняет расчёт
    auto flaky = [&a](const std::vector<double>& x) {
        if (x[4] > 0.9) throw std::runtime_error("нет решения");
        return UncertaintyOutputs{{"Q", a[0] * x[0]}};
    };
    po.samples = 1000;
    PropagationResult rf = propagate(flaky, in, po);
    T::within("сбойные образцы отброшены (≈10 %)", rf.failedEvaluations, 70, 130);
    T::truth("σ посчитано по остальным", std::isfinite(rf.q.at("Q").sd));
}

// ---------------------------------------------------------------------------------------------
Aircraft tiltTri() { return T::aircraftFromJson(T::loadJson(T::dataDir() + "/vtol_tilt_tri_rev7.4.vtol.json")); }

void testPaths() {
    VT_SECTION("Параметры проекта по пути");
    Aircraft ac = tiltTri();
    T::near("surfaces/vtail/sections/0/chord", aircraftValue(ac, "surfaces/vtail/sections/0/chord"), 0.41, 1e-12);
    T::near("surfaces/1/sections/1/chord (по индексу)", aircraftValue(ac, "surfaces/1/sections/1/chord"), 0.29, 1e-12);
    T::near("surfaces/wing/sections/1/leadingEdge/y", aircraftValue(ac, "surfaces/wing/sections/1/leadingEdge/y"), 1.5, 1e-12);
    T::near("surfaces/wing/sections/1/leadingEdge/1 (индекс)", aircraftValue(ac, "surfaces/wing/sections/1/leadingEdge/1"), 1.5, 1e-12);
    Aircraft b = ac;
    setAircraftValue(b, "surfaces/vtail/sections/*/chord", 0.41 + 0.02);
    T::near("* : корень +0.02", b.surfaces[1].sections[0].chord, 0.43, 1e-12);
    T::near("* : конец +0.02 (то же приращение)", b.surfaces[1].sections[1].chord, 0.31, 1e-12);
    T::near("* : крыло не тронуто", b.surfaces[0].sections[0].chord, ac.surfaces[0].sections[0].chord, 0);
    setAircraftValue(b, "rotors/rear/diameter", 0.6);
    T::near("rotors/rear/diameter", b.rotors[2].diameter, 0.6, 1e-12);
    setAircraftValue(b, "refPoint/x", 0.8);
    T::near("refPoint/x", b.refPoint.x, 0.8, 1e-12);
    if (!ac.masses.empty()) {
        const std::string p = "masses/" + ac.masses[0].name + "/position/x";
        setAircraftValue(b, p, ac.masses[0].position.x + 0.1);
        T::near("masses/<имя>/position/x", b.masses[0].position.x, ac.masses[0].position.x + 0.1, 1e-12);
    }
    int errors = 0;
    for (const char* bad : {"surfaces/canard/sections/0/chord", "surfaces/vtail/sections/5/chord", "surfaces/vtail/sections/0/span",
                            "surfaces/vtail/sections/0/leadingEdge", "wings/0/chord", "surfaces/vtail/sections/0/chord/1"}) {
        try {
            (void)aircraftValue(ac, bad);
        } catch (const std::runtime_error& e) {
            ++errors;
            std::printf("   ожидаемая ошибка: %s\n", e.what());
        }
    }
    T::truth("неверные пути — понятная ошибка (6 из 6)", errors == 6);
}

void testPolarScaling() {
    VT_SECTION("Поляры с погрешностью метода");
    std::vector<std::array<double, 4>> rows;
    for (int a = -16; a <= 26; ++a) {
        const double cl = 0.4 + 0.1 * a - (a > 10 ? 0.012 * (a - 10) * (a - 10) : 0) + (a < -8 ? 0.012 * (a + 8) * (a + 8) : 0);
        rows.push_back({double(a), cl, 0.01 + 0.0002 * a * a, -0.1});
    }
    auto id = rows;
    scalePolarRows(id, 1, 1);
    bool same = true;
    for (std::size_t i = 0; i < rows.size(); ++i)
        for (int k = 0; k < 4; ++k) same = same && id[i][k] == rows[i][k];
    T::truth("k = 1, f = 1: поляра не меняется", same);
    auto clmax = [](const std::vector<std::array<double, 4>>& r, bool pos) {
        double m = pos ? -1e9 : 1e9;
        for (const auto& x : r) m = pos ? std::max(m, x[1]) : std::min(m, x[1]);
        return m;
    };
    auto sc = rows;
    scalePolarRows(sc, 1.1, 1.5);
    T::rel("cl max ×1.1", clmax(sc, true), 1.1 * clmax(rows, true), 1e-12);
    T::rel("cl min ×1.1", clmax(sc, false), 1.1 * clmax(rows, false), 1e-12);
    T::near("cl при 0° (ниже 0.5·cl max) не меняется", sc[16][1], rows[16][1], 1e-15);
    T::near("Cd при 5° не меняется", sc[21][2], rows[21][2], 1e-15);
    T::rel("Cd при 12° ×1.5", sc[28][2], 1.5 * rows[28][2], 1e-12);
    T::rel("Cd при −12° ×1.5", sc[4][2], 1.5 * rows[4][2], 1e-12);
    T::truth("Cd при 9° между (плавный переход)", sc[25][2] > rows[25][2] && sc[25][2] < 1.5 * rows[25][2]);
}

// ---------------------------------------------------------------------------------------------
// Вторая схема: обычный самолёт (крыло + горизонтальное оперение), масса точкой.
Aircraft conventional() {
    Aircraft ac;
    ac.name = "обычный самолёт (тест uncertainty)";
    ac.refArea = 0.9;
    ac.refChord = 0.3;
    ac.refSpan = 3.0;
    ac.refPoint = {0.08, 0, 0};
    LiftingSurface w;
    w.id = "wing";
    w.role = SurfaceRole::Wing;
    WingSection a, b;
    a.leadingEdge = {0, 0, 0};
    a.chord = 0.3;
    a.airfoil.name = "NACA 2412";
    b = a;
    b.leadingEdge = {0, 1.5, 0.08};  // поперечное V 3°: Clβ ≠ 0
    w.sections = {a, b};
    LiftingSurface h;
    h.id = "htail";
    h.role = SurfaceRole::HorizontalTail;
    WingSection c, d;
    c.leadingEdge = {1.0, 0, 0.05};
    c.chord = 0.2;
    c.airfoil.name = "NACA 0012";
    d = c;
    d.leadingEdge = {1.0, 0.45, 0.05};
    h.sections = {c, d};
    ac.surfaces = {w, h};
    MassItem m;
    m.name = "всё";
    m.mass = 6;
    m.position = {0.08, 0, 0};
    m.group = "structure";
    ac.masses = {m};
    return ac;
}

FlightCondition cruise(double V, double alpha) {
    FlightCondition fc;
    fc.label = "крейсер";
    fc.airspeed = V;
    fc.alphaDeg = alpha;
    return fc;
}

void testConventional() {
    VT_SECTION("Вторая схема: обычный самолёт, точные связи запаса с ЦТ");
    Aircraft ac = conventional();
    // запас = (Xnp − Xcg)/c, Xnp от ЦТ не зависит: d(запас)/d(x ЦТ) = −1/c точно
    PointResult r = run("uncertainty", ac, cruise(20, 2),
                        {{"base", "vlm"}, {"inputs", "cg_x:0.01; surfaces/htail/sections/*/chord:5%"}, {"methodErrors", "0"}});
    printMessages(r);
    T::truth("статус Ok", r.status == Status::Ok);
    T::rel("d(запас)/d(x ЦТ) = −1/САХ", scalar(r, "d(static_margin_mac)/d(cg_x)"), -1 / 0.3, 0.01);
    T::near("d(Xnp)/d(x ЦТ) = 0", scalar(r, "d(Xnp_m)/d(cg_x)"), 0, 0.01);
    const double dXnp = scalar(r, "d(Xnp_m)/d(surfaces/htail/sections/*/chord)");
    T::truth("больше хорда оперения — фокус назад", dXnp > 0);
    T::near("σ запаса = √((dSM/dx_цт·0.01)² + (dSM/dc·0.01)²)", scalar(r, "static_margin_mac_sd"),
            std::hypot(scalar(r, "d(static_margin_mac)/d(cg_x)") * 0.01,
                       scalar(r, "d(static_margin_mac)/d(surfaces/htail/sections/*/chord)") * 0.01),
            1e-12);
    // прямой расчёт vlm в номинале — то же значение
    PointResult v = run("vlm", ac, cruise(20, 2), {{"derivatives", "1"}, {"fields", "0"}});
    T::near("номинал Xnp = прямой расчёт vlm", scalar(r, "Xnp_m_nominal"), v.derivatives->neutralPointX, 1e-9);
    // ЦТ далеко назад: запас при p05 отрицателен → замечание
    Aircraft aft = ac;
    aft.masses[0].position.x = v.derivatives->neutralPointX - 0.01;
    PointResult ra = run("uncertainty", aft, cruise(20, 2), {{"base", "vlm"}, {"inputs", "cg_x:0.01"}, {"methodErrors", "0"}});
    T::truth("запас +3 % САХ при σ ЦТ 1 см: замечание static_margin_uncertain", hasFinding(ra, "static_margin_uncertain"));
    T::truth("при номинальном ЦТ (запас большой) замечания нет", !hasFinding(r, "static_margin_uncertain"));

    // Монте-Карло полным расчётом: запас линеен по ЦТ, σ = |dSM/dx|·σ_x
    PointResult mc = run("uncertainty", ac, cruise(20, 2),
                         {{"base", "vlm"}, {"inputs", "cg_x:0.01"}, {"methodErrors", "0"}, {"method", "mc"}, {"samples", "400"}});
    T::truth("Монте-Карло: статус Ok", mc.status == Status::Ok);
    T::rel("Монте-Карло, 400 образцов: σ запаса = |dSM/dx_цт|·0.01 (±10 %, 3σ выборки)", scalar(mc, "static_margin_mac_sd"),
           std::abs(scalar(r, "d(static_margin_mac)/d(cg_x)")) * 0.01, 0.10);
    T::near("Монте-Карло: расчётов 400 + 3", scalar(mc, "uncertainty_evaluations"), 403, 0);

    // погрешности методов: поляры с k = 1 дают тот же CL, CD, что прямой расчёт
    PointResult m = run("uncertainty", ac, cruise(20, 6), {{"base", "vlm"}, {"methodErrors", "1"}});
    printMessages(m);
    PointResult v6 = run("vlm", ac, cruise(20, 6), {{"derivatives", "1"}, {"fields", "0"}});
    T::rel("номинал с внешними полярами airfoil2d = прямой расчёт: CL", scalar(m, "CL_nominal"), v6.coeffs.CL, 1e-9);
    T::rel("номинал с внешними полярами airfoil2d = прямой расчёт: CD", scalar(m, "CD_nominal"), v6.coeffs.CD, 1e-9);
    T::truth("Cd за 10° занижен: среднее CD выше номинала", scalar(m, "CD_mean") >= scalar(m, "CD_nominal"));
    T::rel("Clβ: σ = 7.5 % (±15 % как 2σ) при единственном источнике", scalar(m, "Clb_sd"), 0.075 * std::abs(scalar(m, "Clb_nominal")), 0.01);
    T::truth("доля Clβ от err:clb = 1", std::abs(scalar(m, "share(Clb,err:clb)") - 1) < 1e-9);
    // у самолёта без тел и роторов нет err:body и err:ct
    T::truth("нет тел — нет err:body", std::isnan(scalar(m, "d(CL)/d(err:body)")));
    T::truth("нет роторов — нет err:ct", std::isnan(scalar(m, "d(CL)/d(err:ct)")));
}

// ---------------------------------------------------------------------------------------------
// Ручная формула (tools/benchmarks/handcalc_example.py): фокус крыло + оперение по V_H.
struct Panel { double S, mac, xac, zmac, AR, lam, spanHalf, dihedral; };

Panel panelOf(const LiftingSurface& s) {
    const auto &a = s.sections.front(), &b = s.sections.back();
    const double cr = a.chord, ct = b.chord;
    const double dy = b.leadingEdge.y - a.leadingEdge.y, dz = b.leadingEdge.z - a.leadingEdge.z;
    const double sh = std::hypot(dy, dz), lam = ct / cr, Sh = (cr + ct) / 2 * sh;
    const double mac = 2.0 / 3 * cr * (1 + lam + lam * lam) / (1 + lam), f = (1 + 2 * lam) / (3 * (1 + lam));
    const double xle = a.leadingEdge.x + (b.leadingEdge.x - a.leadingEdge.x) * f;
    return {2 * Sh, mac, xle + 0.25 * mac, a.leadingEdge.z + dz * f, std::pow(2 * sh, 2) / (2 * Sh), lam, sh, std::atan2(dz, dy)};
}

double xnpHand(const Aircraft& ac, bool fullFormula) {
    const Panel W = panelOf(ac.surfaces[0]), Tl = panelOf(ac.surfaces[1]);
    auto helmbold = [](double A, double a0) {
        const double k = a0 / (2 * kPi);
        return a0 * A / (2 * k + std::sqrt(A * A + 4 * k * k));
    };
    const double a0 = 0.103 * 180 / kPi;
    const double aw = helmbold(W.AR, a0), at = helmbold(Tl.AR, a0) * std::pow(std::cos(Tl.dihedral), 2), eta = 0.9;
    const double A = W.AR, KA = 1 / A - 1 / (1 + std::pow(A, 1.7)), Kl = (10 - 3 * W.lam) / 7;
    const double lH = Tl.xac - W.xac, hH = Tl.zmac - W.zmac, b = 2 * W.spanHalf;
    const double KH = (1 - std::abs(hH) / b) / std::cbrt(2 * lH / b);
    const double deda = 4.44 * std::pow(KA * Kl * KH, 1.19);
    const double S = W.S, c = W.mac;
    const double VH = Tl.S * lH / (S * c);
    const double tail = eta * at * (1 - deda);
    if (!fullFormula) return W.xac + c * VH * tail / aw;
    // полная формула: подъёмная сила оперения и в знаменателе
    return (W.xac * aw + Tl.xac * tail * Tl.S / S) / (aw + tail * Tl.S / S);
}

void testTiltTriTail() {
    VT_SECTION("tilt-tri ред. 7.4: dXnp/dS V-оперения против ручной формулы V_H (handcalc)");
    Aircraft ac = tiltTri();
    const double h = 0.01;
    const std::string p = "surfaces/vtail/sections/*/chord";
    // ручная формула: та же вариация (обе хорды +δ), центральная разность
    Aircraft ap = ac, am = ac;
    setAircraftValue(ap, p, 0.41 + h);
    setAircraftValue(am, p, 0.41 - h);
    const double dS = panelOf(ap.surfaces[1]).S - panelOf(am.surfaces[1]).S;
    const double handVH = (xnpHand(ap, false) - xnpHand(am, false)) / dS;
    const double handFull = (xnpHand(ap, true) - xnpHand(am, true)) / dS;
    std::printf("   ручной фокус крыло + оперение: V_H %.4f м, полная формула %.4f м (handcalc: 0.854)\n", xnpHand(ac, false), xnpHand(ac, true));
    T::rel("ручной фокус совпадает с docs/handcalc (0.854 м)", xnpHand(ac, false), 0.854, 0.002);
    const auto t0 = std::chrono::steady_clock::now();
    PointResult r = run("uncertainty", ac, cruise(20, 2), {{"base", "vlm"}, {"inputs", p + ":0.01"}, {"methodErrors", "0"}});
    const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    printMessages(r);
    const double dXdc = scalar(r, "d(Xnp_m)/d(" + p + ")");
    const double ours = dXdc * 2 * h / dS;  // dXnp/dS = (dXnp/dδc)·(2δ/ΔS)
    std::printf("   vlm: dXnp/dδc = %.4f, dS/dδc = %.4f м → dXnp/dS = %.4f 1/м; ручная V_H %.4f, полная %.4f; %.1f с\n", dXdc, dS / (2 * h),
                ours, handVH, handFull, sec);
    // Упрощённая формула handcalc x_np = x_ac,w + c·η·V_H·a_t/a_w·(1 − dε/dα) не учитывает подъёмную силу
    // оперения в знаменателе (a_w + η·S_t/S·a_t·(1 − dε/dα)); для этого оперения это +19 % к производной.
    // Эталон ±20 % — полная формула той же методики; упрощённая показана для сравнения.
    T::rel("dXnp/dS_vtail: vlm против ручной формулы (полная форма V_H, ±20 %)", ours, handFull, 0.20);
    T::within("dXnp/dS_vtail: упрощённая V_H завышает (handVH/полная = 1 + η·S_t·a_t(1−ε')/(S·a_w))", handVH / handFull, 1.10, 1.30);
    PointResult nb = run("uncertainty", ac, cruise(20, 2), {{"base", "vlm"}, {"inputs", p + ":0.01"}, {"methodErrors", "0"}, {"bodies", "0"}});
    const double oursNoBodies = scalar(nb, "d(Xnp_m)/d(" + p + ")") * 2 * h / dS;
    std::printf("   без тел: dXnp/dS = %.4f 1/м\n", oursNoBodies);
    T::rel("dXnp/dS_vtail без тел (как в ручной формуле): против полной формулы (±20 %)", oursNoBodies, handFull, 0.20);
    // Независимый VLM проверяющего (tools/review, geom::buildLattice 10×50, без тел, невязкий, data/avl/vtol.avl,
    // обе хорды ±0.01 м): dXnp/dS = 0.0695 1/м (комментарий к PR 19). Другая решётка и файл AVL — допуск ±7 %.
    T::rel("dXnp/dS_vtail без тел против независимого VLM проверяющего 0.0695 (±7 %)", oursNoBodies, 0.0695, 0.07);
    T::within("запас tilt-tri в номинале (AVL 12.4 %, ручной 15–17 %)", scalar(r, "static_margin_mac_nominal"), 0.08, 0.20);
}

bool hasMessage(const PointResult& pr, const std::string& part) {
    for (const auto& m : pr.messages)
        if (m.level == Message::Level::Warning && m.text.find(part) != std::string::npos) return true;
    return false;
}

void testExplicitBlade() {
    VT_SECTION("лопасть вне калибровки (явная или другой винт): Warning о систематике BEMT (NACA TR-640, Beaver)");
    Aircraft ac = tiltTri();
    const std::map<std::string, std::string> o{{"base", "vlm"}, {"inputs", "mass:0.3"}, {"methodErrors", "0"}, {"bodies", "0"}};
    PointResult r0 = run("uncertainty", ac, cruise(20, 2), o);
    T::truth("лопасть по умолчанию (калибровка стенда): Warning нет", !hasMessage(r0, "лопасть задана явно"));
    ac.rotors.back().blade = defaultBladeStations(ac.rotors.back());
    PointResult r = run("uncertainty", ac, cruise(20, 2), o);
    printMessages(r);
    T::truth("статус Ok", r.status == Status::Ok);
    T::truth("явная лопасть: Warning с id ротора", hasMessage(r, "лопасть задана явно (" + ac.rotors.back().id + ")"));
    T::truth("tilt-tri 22.1×7.4: Warning о переносе калибровки нет", !hasMessage(r0, "отличается от калибровочного"));
    Aircraft big = tiltTri();
    big.rotors.front().diameter *= 1.15;  // другой винт: D +15 %, P/D −13 %
    PointResult rb = run("uncertainty", big, cruise(20, 2), o);
    T::truth("сгенерированная лопасть D +15 %: Warning о переносе калибровки с id ротора",
             hasMessage(rb, "винт (" + big.rotors.front().id + ") отличается от калибровочного"));
}

// МНК y = a + b·x + c·x²: a, b, σ остатков, стандартная ошибка b
struct QuadFit { double a, b, sd, seB, maxRes; };
QuadFit fitQuad(const std::vector<std::pair<double, double>>& pts) {
    double S[5] = {0, 0, 0, 0, 0}, Y[3] = {0, 0, 0};
    for (const auto& [x, y] : pts) {
        double p = 1;
        for (int j = 0; j < 5; ++j) { S[j] += p; if (j < 3) Y[j] += p * y; p *= x; }
    }
    auto det3 = [](double a, double b, double c, double d, double e, double f, double g, double h, double i) {
        return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g);
    };
    const double D = det3(S[0], S[1], S[2], S[1], S[2], S[3], S[2], S[3], S[4]);
    QuadFit q{};
    q.a = det3(Y[0], S[1], S[2], Y[1], S[2], S[3], Y[2], S[3], S[4]) / D;
    q.b = det3(S[0], Y[0], S[2], S[1], Y[1], S[3], S[2], Y[2], S[4]) / D;
    const double c = det3(S[0], S[1], Y[0], S[1], S[2], Y[1], S[2], S[3], Y[2]) / D;
    double rss = 0;
    for (const auto& [x, y] : pts) {
        const double e = y - (q.a + q.b * x + c * x * x);
        rss += e * e;
        q.maxRes = std::max(q.maxRes, std::abs(e));
    }
    q.sd = std::sqrt(rss / (static_cast<double>(pts.size()) - 3));
    q.seB = q.sd * std::sqrt((S[0] * S[4] - S[2] * S[2]) / D);
    return q;
}

void testTiltTriCruiseTrim() {
    VT_SECTION("tilt-tri: крейсер по балансировке (base trim) — шум trim с allocTol 1e-4 и производная по массе");
    Aircraft ac = tiltTri();
    for (auto& m : ac.motors) { m.r0 = 0.0482; m.i0 = 2.6; m.maxCurrent = 81; }
    const double m0 = 16.68;
    auto sweep = [&](const std::map<std::string, std::string>& o) {
        std::vector<std::pair<double, double>> pts;
        for (int k = -10; k <= 10; ++k) {
            const double dm = 0.04 * k;
            Aircraft a2 = ac;
            for (auto& m : a2.masses) m.mass *= (m0 + dm) / m0;
            for (auto& m : a2.motors) m.mass *= (m0 + dm) / m0;
            pts.push_back({dm, scalar(run("trim", a2, cruise(20, 2), o), "power_electric_W")});
        }
        return fitQuad(pts);
    };
    const QuadFit f3 = sweep({}), f4 = sweep({{"allocTol", "1e-4"}});
    std::printf("   trim по массе (21 точка): allocTol 1e-3 σ %.3f Вт (max %.3f), 1e-4 σ %.4f Вт (max %.4f); P %.1f Вт\n",
                f3.sd, f3.maxRes, f4.sd, f4.maxRes, f4.a);
    T::truth("крейсер: шум trim с allocTol 1e-4 σ ≤ kCruiseTrimPowerNoiseW 0,05 Вт (с 1e-3 — 0,23 Вт)", f4.sd <= 0.05);
    const double elasFit = f4.b * m0 / f4.a, seFit = f4.seB * m0 / f4.a;
    PointResult r = run("uncertainty", ac, cruise(20, 2), {{"base", "trim"}, {"inputs", "mass:0.3"}, {"methodErrors", "0"}, {"hover", "0"}});
    T::truth("статус Ok", r.status == Status::Ok);
    const double elas = scalar(r, "d(power_cruise_W)/d(mass)") * m0 / scalar(r, "power_cruise_W_nominal");
    const double re = scalar(r, "relerr(d(power_cruise_W)/d(mass))");
    std::printf("   uncertainty (base trim): dlnP/dln m %.4f ± %.2f %%; МНК %.4f ± %.4f\n", elas, 100 * re, elasFit, seFit);
    T::near("крейсер: dlnP/dln m uncertainty = МНК по 21 trim (relerr и 2σ МНК, 95 %)", elas, elasFit,
            std::hypot(re * std::abs(elasFit), 2 * seFit) + 1e-4);
}

void testTiltTriFull() {
    VT_SECTION("tilt-tri ред. 7.4: полный перенос (входы проекта + погрешности методов, висение)");
    Aircraft ac = tiltTri();
    for (auto& m : ac.motors) { m.r0 = 0.0482; m.i0 = 2.6; m.maxCurrent = 81; }  // паспорт V6215 (PR 15)
    const auto t0 = std::chrono::steady_clock::now();
    PointResult r = run("uncertainty", ac, cruise(20, 2),
                        {{"base", "vlm"}, {"inputs", "mass:0.3; cg_x:0.005; dragAreaExtra_m2:0.003"}, {"err.ct", "0.04"}});
    const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    printMessages(r);
    std::printf("   %.0f расчётов за %.1f с\n", scalar(r, "uncertainty_evaluations"), sec);
    T::truth("статус Ok", r.status == Status::Ok);
    for (const char* q : {"Xnp_m", "static_margin_mac", "CLa", "Cnb", "Clb", "power_hover_W", "hover_T_over_W_max"}) {
        const std::string k = q;
        std::printf("   %-20s номинал %10.5g  среднее %10.5g  σ %9.3g  p05 %10.5g  p95 %10.5g\n", q, scalar(r, k + "_nominal"),
                    scalar(r, k + "_mean"), scalar(r, k + "_sd"), scalar(r, k + "_p05"), scalar(r, k + "_p95"));
        T::truth(k + ": есть номинал и σ > 0", std::isfinite(scalar(r, k + "_nominal")) && scalar(r, k + "_sd") > 0);
    }
    for (const auto& [k, v] : r.scalars)
        if (k.rfind("d(power_hover_W)", 0) == 0 || k.rfind("d(hover_T", 0) == 0) std::printf("   %s = %.5g\n", k.c_str(), v);
    for (const auto& [k, v] : r.scalars)
        if (k.rfind("share(static_margin_mac", 0) == 0 || k.rfind("share(power_hover_W", 0) == 0) std::printf("   %s = %.3f\n", k.c_str(), v);
    T::rel("d(запас)/d(x ЦТ) = −1/САХ (0.322)", scalar(r, "d(static_margin_mac)/d(cg_x)"), -1 / 0.322, 0.01);
    // теория импульса: P ∝ m^1.5 при постоянном FM и КПД привода
    const double m0 = 16.68;
    const double tw = scalar(r, "d(hover_T_over_W_max)/d(mass)") * m0 / scalar(r, "hover_T_over_W_max_nominal");
    T::near("d ln(T/W) / d ln m = −1 (тяга от массы не зависит)", tw, -1, 0.02);
    T::truth("тела: доля тонкого тела 40–100 % сдвигает фокус вперёд меньше → среднее Xnp ≥ номинала",
             scalar(r, "Xnp_m_mean") >= scalar(r, "Xnp_m_nominal") - 1e-6);
    // err:ct через BemtOptions::bladeChordScale: σ(CT) = err.ct/2 → d ln(T/W)/d(err:ct)·σ ≈ err.ct/2 (тяга ∝ CT)
    const double sdCt = scalar(r, "d(hover_T_over_W_max)/d(err:ct)") / scalar(r, "hover_T_over_W_max_nominal");
    T::truth("лопасть по умолчанию: err:ct учтена (bladeChordScale)", std::isfinite(sdCt));
    double sigK = 0;
    for (const auto& m : r.messages) {
        const auto p = m.text.find("σ множителя хорды ");
        if (p != std::string::npos) sigK = std::stod(m.text.substr(p + std::string("σ множителя хорды ").size()));
    }
    T::rel("err:ct: σ(T_max)/T_max = err.ct/2 = 2 % (калибровка σ хорды по BEMT)", sdCt * sigK, 0.02, 0.15);
    // err:cp через BemtOptions::bladeCdScale: σ(P_висения)/P = err.cp/2 = 1,6 % (тяга в висении задана весом)
    double sigCd = 0;
    for (const auto& m : r.messages) {
        const auto p = m.text.find("σ множителя Cd ");
        if (p != std::string::npos) sigCd = std::stod(m.text.substr(p + std::string("σ множителя Cd ").size()));
    }
    T::truth("err:cp учтена (bladeCdScale)", sigCd > 0);
    const double sdCp = scalar(r, "d(power_hover_W)/d(err:cp)") * sigCd / scalar(r, "power_hover_W_nominal");
    std::printf("   err:cp: σ множителя Cd %.4f, σ(P_висения)/P %.4f\n", sigCd, sdCp);
    T::rel("err:cp: σ(P_висения)/P = err.cp/2 = 1,6 % (калибровка σ Cd по BEMT при той же тяге)", sdCp, 0.016, 0.15);
    PointResult t = run("trim", ac, [&] {
        FlightCondition f;
        for (const auto& ro : ac.rotors) f.rotors[ro.id].tiltDeg = ro.tiltMaxDeg;
        return f;
    }(), {{"allocTol", "1e-4"}});  // uncertainty передаёт trim allocTol 1e-4
    T::rel("мощность висения: номинал uncertainty = прямой trim", scalar(r, "power_hover_W_nominal"), scalar(t, "power_electric_W"), 1e-9);

    // Ожидаемая эластичность dlnP_эл/dln m — разложением, независимо от конечной разности uncertainty.
    // Висение: T_i ∝ m (распределение тяги задаёт равновесие моментов, от массы не зависит);
    // P_вал = T^1.5 / (FM·√(2ρA)) ⇒ dlnP_вал/dlnT = 1.5 − dlnFM/dlnT (FM растёт с нагрузкой → < 1.5);
    // P_эл = P_вал/η_привода(ω, Q) ⇒ + dln(P_эл/P_вал)/dlnT (потери I²R растут быстрее мощности → > 0).
    // Обе производные — по BEMT и модели electric на каждом винте при его тяге из trim.
    {
        FlightCondition fh;
        for (const auto& ro : ac.rotors) fh.rotors[ro.id].tiltDeg = ro.tiltMaxDeg;
        BemtOptions bo;
        bo.rho = fh.atm.rho; bo.mu = fh.atm.mu; bo.a = fh.atm.a;
        const int nOn = static_cast<int>(ac.rotors.size());
        const double eps = 0.02;
        double sumP = 0, sumPkEl = 0, sumPkShaft = 0, sumPshaft = 0;
        for (const auto& ro : ac.rotors) {
            const auto c = t.byComponent.find("rotor:" + ro.id);
            T::truth("висение: есть сила ротора " + ro.id, c != t.byComponent.end());
            if (c == t.byComponent.end()) continue;
            const double Ti = c->second.force.norm();
            const Motor* mo = nullptr;
            for (const auto& m : ac.motors) if (m.id == ro.motorId) mo = &m;
            const BladeGeom bg = makeBlade(ro, bo, 24);
            auto at = [&](double T, double& pShaft, double& pEl, double& fm) -> double {
                const double w = omegaForThrust(bg, T, {0, 0}, ro.spin, bo, 3000);
                const BemtResult b = solveBemt(bg, w, {0, 0}, ro.spin, bo);
                ElectricOptions eo;
                const ElectricPoint e = electricPoint(*mo, ac.batteries.front(), w, b.Q, nOn, eo);
                pShaft = b.P; pEl = e.powerElectric; fm = b.FM;
                return b.T;  // фактическая тяга (бисекция по Ω даёт её с невязкой)
            };
            double ps0, pe0, fm0, psp, pep, fmp, psm, pem, fmm;
            at(Ti, ps0, pe0, fm0);
            const double tp = at(Ti * (1 + eps), psp, pep, fmp), tm = at(Ti * (1 - eps), psm, pem, fmm);
            const double d = std::log(tp / tm);
            const double kFm = std::log(fmp / fmm) / d, kShaft = std::log(psp / psm) / d, kEl = std::log(pep / pem) / d;
            std::printf("   %-8s T %.2f Н  FM %.3f  dlnFM/dlnT %.3f  dlnP_вал/dlnT %.3f  dlnP_эл/dlnT %.3f  P_эл %.0f Вт\n",
                        ro.id.c_str(), Ti, fm0, kFm, kShaft, kEl, pe0);
            T::near("висение " + ro.id + ": dlnP_вал/dlnT = 1.5 − dlnFM/dlnT (тождество FM = T^1.5/(P·√(2ρA)))", kShaft, 1.5 - kFm, 1e-3);
            sumP += pe0; sumPkEl += pe0 * kEl; sumPshaft += ps0; sumPkShaft += ps0 * kShaft;
        }
        const double kShaftAll = sumPkShaft / sumPshaft, kExpected = sumPkEl / sumP;
        T::rel("висение: Σ P_эл по отдельным винтам = P_эл trim (то же разложение)", sumP, scalar(t, "power_electric_W"), 0.02);
        std::printf("   разложение: dlnP_вал/dln m %.3f, dlnP_эл/dln m %.3f\n", kShaftAll, kExpected);
        // Прямая эластичность trim: 21 расчёт по массе ±0,4 кг, МНК y = a + b·dm + c·dm² — шум балансировки
        // усредняется; остатки МНК дают сам шум (σ_шум) и стандартную ошибку наклона.
        double S[5] = {0, 0, 0, 0, 0}, Y[3] = {0, 0, 0};
        std::vector<std::pair<double, double>> pts;
        for (int k = -10; k <= 10; ++k) {
            const double dm = 0.04 * k;
            Aircraft a2 = ac;
            for (auto& m : a2.masses) m.mass *= (m0 + dm) / m0;
            for (auto& m : a2.motors) m.mass *= (m0 + dm) / m0;
            const double y = scalar(run("trim", a2, fh, {}), "power_electric_W");
            pts.push_back({dm, y});
            double p = 1;
            for (int j = 0; j < 5; ++j) { S[j] += p; if (j < 3) Y[j] += p * y; p *= dm; }
        }
        // нормальные уравнения 3×3 (Крамер)
        auto det3 = [](double a, double b, double c, double d, double e, double f, double g, double h, double i) {
            return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g);
        };
        const double D = det3(S[0], S[1], S[2], S[1], S[2], S[3], S[2], S[3], S[4]);
        const double fa = det3(Y[0], S[1], S[2], Y[1], S[2], S[3], Y[2], S[3], S[4]) / D;
        const double fb = det3(S[0], Y[0], S[2], S[1], Y[1], S[3], S[2], Y[2], S[4]) / D;
        const double fc = det3(S[0], S[1], Y[0], S[1], S[2], Y[1], S[2], S[3], Y[2]) / D;
        double rss = 0, rmax = 0;
        for (const auto& [x, y] : pts) {
            const double e = y - (fa + fb * x + fc * x * x);
            rss += e * e;
            rmax = std::max(rmax, std::abs(e));
        }
        const double sNoise = std::sqrt(rss / (static_cast<double>(pts.size()) - 3));
        // стандартная ошибка наклона b: σ·√((XᵀX)⁻¹)₁₁, (XᵀX)⁻¹₁₁ = (S0·S4 − S2²)/D
        const double seB = sNoise * std::sqrt((S[0] * S[4] - S[2] * S[2]) / D);
        const double elasFit = fb * m0 / fa, seFit = seB * m0 / fa;
        std::printf("   trim по массе (21 точка): шум σ %.2f Вт, max %.2f Вт; dlnP/dln m = %.3f ± %.3f\n", sNoise, rmax, elasFit, seFit);
        // на старом VLM (до physics PR 56) σ 1,9–2,6 Вт, max 5 Вт
        T::truth("шум балансировки в висении с обдувом σ ≤ kHoverTrimPowerNoiseW 0,01 Вт (константа uncertainty)", sNoise <= 0.01);
        // разложение против прямой эластичности: 3σ МНК + 0,5 % (допущение T_i ∝ m и Σ P_эл по винтам −0,01 %)
        T::near("dlnP/dln m: BEMT+electric по винтам = МНК по 21 trim (3σ наклона + 0,5 %)", kExpected, elasFit,
                3 * seFit + 0.005 * elasFit);
        PointResult rc = run("uncertainty", ac, cruise(20, 2),
                             {{"base", "vlm"}, {"inputs", "mass:0.3"}, {"methodErrors", "0"}, {"hoverSlipstream", "constant"}});
        const double elasC = scalar(rc, "d(power_hover_W)/d(mass)") * m0 / scalar(rc, "power_hover_W_nominal");
        // uncertainty, hoverSlipstream=constant: trim без обдува поверхностей, гладко
        // (шум 0,01 Вт), обдув — множитель f = P(обдув)/P(без) из номинала. Постоянный множитель теряет рост доли
        // download с массой: ошибка эластичности k_f·(f − 1), k_f — эластичность доли по массе. По МНК с обдувом
        // (1,440) и без него (1,421) k_f ≈ 1,5; допуск берёт k_f ≤ 2 плюс 95 % МНК.
        const double re = scalar(rc, "relerr(d(power_hover_W)/d(mass))"), fSlip = scalar(rc, "hover_slipstream_ratio");
        std::printf("   uncertainty (constant): dlnP/dln m %.3f, погрешность производной ±%.2f %%, f %.4f\n", elasC, 100 * re, fSlip);
        T::within("constant: download в висении 0…3 % мощности", fSlip, 1.0, 1.03);
        T::within("constant: relerr = 2·(f − 1) + шум (0,01 Вт, ≤ 0,5 %)", re - 2 * (fSlip - 1), 0.0, 0.005);
        T::near("dlnP/dln m: uncertainty (constant) = МНК по 21 trim с обдувом (relerr + 2σ МНК)", elasC, elasFit,
                re * elasFit + 2 * seFit);
        // по умолчанию hoverSlipstream=full: обдув в каждом расчёте (шум 0,01 Вт)
        PointResult rf = run("uncertainty", ac, cruise(20, 2), {{"base", "vlm"}, {"inputs", "mass:0.3"}, {"methodErrors", "0"}});
        T::truth("по умолчанию hoverSlipstream=full: множителя обдува нет", !std::isfinite(scalar(rf, "hover_slipstream_ratio")));
        const double elasF = scalar(rf, "d(power_hover_W)/d(mass)") * m0 / scalar(rf, "power_hover_W_nominal");
        const double reF = scalar(rf, "relerr(d(power_hover_W)/d(mass))");
        std::printf("   uncertainty (full): dlnP/dln m %.3f, погрешность производной ±%.1f %%\n", elasF, 100 * reF);
        T::truth("full: погрешность производной от шума ≤ 0,5 % (было ≈4 % при шуме 3 Вт)", reF <= 0.005);
        T::near("full: dlnP/dln m = МНК по 21 trim с точностью 0,2 % (шум trim < 0,01 Вт)", elasF, elasFit, 0.002 * elasFit);
        // допуск 95 %: relerr (95 %) и 2σ МНК
        T::near("dlnP/dln m: uncertainty (full) = МНК по 21 trim (95 %: relerr и 2σ МНК)", elasF, elasFit,
                std::hypot(reF * elasFit, 2 * seFit));
        T::within("dlnP_вал/dln m < 1.5: FM растёт с нагрузкой", kShaftAll, 1.0, 1.5);
    }
}

}  // namespace

int main() {
    try {
        testLinearExact();
        testNoiseStep();
        testMonteCarlo();
        testPaths();
        testPolarScaling();
        testConventional();
        testTiltTriTail();
        testExplicitBlade();
        testTiltTriFull();
        testTiltTriCruiseTrim();
    } catch (const std::exception& e) {
        std::printf("FAIL | исключение: %s\n", e.what());
        return 1;
    }
    return T::finish("test_uncertainty");
}
