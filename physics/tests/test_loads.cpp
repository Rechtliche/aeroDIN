// test_loads.cpp — нагрузки на конструкцию (решатель "loads") и диаграмма V–n.
//  1) интегрирование по половине против точных формул: равномерная нагрузка (L·b/8), эллиптическая
//     (L/2·4b/(6π)), точечная масса (−n·m·g·s), кручение от смещения упругой оси и от cm; левая половина
//     и киль — те же знаки;
//  2) формула Пратта и точки V–n, посчитанные вручную (числа в комментариях);
//  3) решатель через реестр на прямоугольном крыле λ 8: сумма сил полос = сила VLM, симметрия, корневой
//     изгиб между эллипсом и прямоугольником, разгрузка массой = n·m·g·s, CLα ≈ теория, перегрузка в
//     режимах alpha и trim, замечание root_bending_over_limit.
#include <cmath>
#include <map>

#include "support/check.hpp"
#include "support/project_json.hpp"
#include "vtol/physics/loads.hpp"
#include "vtol/solver.hpp"

using namespace vtol;
using namespace vtol::physics;
namespace T = vtol::test;

namespace {

constexpr double kPiL = 3.14159265358979323846;
constexpr double g0 = 9.80665;

// Правая половина крыла вдоль +y, нормаль +z, хорда +x; упругая ось на xea хорды, силы в 1/4 хорды.
LoadStrip strip(double y0, double y1, double chord, double xea, const Vec3& F, double side = 1) {
    LoadStrip s;
    s.s = 0.5 * (y0 + y1);
    s.width = y1 - y0;
    s.chord = chord;
    s.eSpan = {0, side, 0};
    s.eNormal = {0, 0, 1};
    s.eChord = {1, 0, 0};
    s.axisPoint = {xea * chord, side * s.s, 0};
    s.forcePoint = {0.25 * chord, side * s.s, 0};
    s.force = F;
    return s;
}

void testIntegration() {
    VT_SECTION("Интегрирование нагрузок по половине: точные формулы");
    const double L = 100, b = 3, sHalf = b / 2;
    // равномерная: M_корня = (L/2)·(s/2) = L·b/8 = 37.5 Н·м; Q_корня = L/2
    {
        const int N = 37;
        std::vector<LoadStrip> st;
        for (int i = 0; i < N; ++i) st.push_back(strip(sHalf * i / N, sHalf * (i + 1) / N, 0.3, 0.25, {0, 0, L / 2 / N}));
        HalfLoads h = integrateHalf(st, {}, {0.075, 0, 0});
        T::rel("равномерная: корневой изгиб = L·b/8", h.rootBending, L * b / 8, 1e-9);
        T::rel("равномерная: корневая перерезывающая = L/2", h.rootShear, L / 2, 1e-12);
        // в середине полосы k: M(y) = w·(s − y)²/2, Q = w·(s − y)
        const int k = 20;
        const double w = L / 2 / sHalf, y = h.s[k];
        T::rel("равномерная: изгиб на y = " + std::to_string(y), h.bending[k], w * std::pow(sHalf - y, 2) / 2, 1e-9);
        T::rel("равномерная: перерезывающая на y", h.shear[k], w * (sHalf - y), 1e-9);
        T::near("равномерная: кручение = 0 (ось в 1/4 хорды)", h.rootTorsion, 0, 1e-12);
        // левая половина — те же знаки
        std::vector<LoadStrip> sl;
        for (int i = 0; i < N; ++i) sl.push_back(strip(sHalf * i / N, sHalf * (i + 1) / N, 0.3, 0.25, {0, 0, L / 2 / N}, -1));
        HalfLoads hl = integrateHalf(sl, {}, {0.075, 0, 0});
        T::rel("левая половина: корневой изгиб тот же и > 0", hl.rootBending, L * b / 8, 1e-9);
    }
    // эллиптическая: l(y) = l0·√(1 − (y/s)²), l0 = 2L/(π s); M_корня = L/2 · 4b/(6π) = 31.831 Н·м
    {
        auto F = [&](double u) { return (u * std::sqrt(1 - u * u) + std::asin(u)) / 2; };  // ∫√(1−u²)du
        const double l0 = 2 * L / (kPiL * sHalf);
        for (int N : {100, 400}) {
            std::vector<LoadStrip> st;
            for (int i = 0; i < N; ++i) {
                const double u0 = std::sin(0.5 * kPiL * i / N), u1 = std::sin(0.5 * kPiL * (i + 1) / N);
                st.push_back(strip(u0 * sHalf, u1 * sHalf, 0.3, 0.25, {0, 0, l0 * sHalf * (F(u1) - F(u0))}));
            }
            HalfLoads h = integrateHalf(st, {}, {0.075, 0, 0});
            T::rel("эллиптическая (" + std::to_string(N) + " полос): корневой изгиб = L/2·4b/(6π)", h.rootBending,
                   L / 2 * 4 * b / (6 * kPiL), N == 100 ? 2e-3 : 5e-4);
            T::rel("эллиптическая: корневая перерезывающая = L/2", h.rootShear, L / 2, 1e-9);
        }
    }
    // точечная масса m = 0.5 кг на s = 1.0 м при n = 3: Q = −n·m·g, M = −n·m·g·s
    {
        std::vector<LoadStrip> st{strip(0, 1.5, 0.3, 0.25, {})};
        PointLoad pm;
        pm.s = 1.0;
        pm.point = {0.1, 1.0, 0};
        pm.force = {0, 0, -3 * 0.5 * g0};
        HalfLoads h = integrateHalf(st, {pm}, {0.075, 0, 0});
        T::rel("точечная масса: корневая перерезывающая −n·m·g", h.rootShear, -3 * 0.5 * g0, 1e-12);
        T::rel("точечная масса: корневой изгиб −n·m·g·s", h.rootBending, -3 * 0.5 * g0 * 1.0, 1e-12);
        // масса за осью (x 0.1 > 0.075, x назад) тянет заднюю кромку вниз: кручение на кабрирование, > 0
        T::rel("точечная масса: кручение n·m·g·(x_массы − x_оси), на кабрирование", h.rootTorsion,
               3 * 0.5 * g0 * (0.1 - 0.075), 1e-12);
        T::near("точечная масса: снаружи от массы нагрузки нет", h.shear[0], -3 * 0.5 * g0, 1e-12);  // полоса s = 0.75 < 1
    }
    // кручение: подъёмная сила в 1/4 хорды, ось на 0.40 хорды (0.3 м): T = (L/2)·0.15·0.3 на кабрирование;
    // плюс собственный момент полос m0 = 2 Н·м вокруг +y (на кабрирование)
    {
        const int N = 10;
        std::vector<LoadStrip> st;
        for (int i = 0; i < N; ++i) {
            LoadStrip s = strip(sHalf * i / N, sHalf * (i + 1) / N, 0.3, 0.40, {0, 0, L / 2 / N});
            s.moment = {0, 2.0 / N, 0};
            st.push_back(s);
        }
        HalfLoads h = integrateHalf(st, {}, {0.12, 0, 0});
        T::rel("кручение: (L/2)·Δx + m0", h.rootTorsion, L / 2 * 0.15 * 0.3 + 2.0, 1e-12);
        std::vector<LoadStrip> sl;
        for (int i = 0; i < N; ++i) {
            LoadStrip s = strip(sHalf * i / N, sHalf * (i + 1) / N, 0.3, 0.40, {0, 0, L / 2 / N}, -1);
            s.moment = {0, 2.0 / N, 0};  // на левой половине кабрирование — тоже +y
            sl.push_back(s);
        }
        HalfLoads hl = integrateHalf(sl, {}, {0.12, 0, 0});
        T::rel("кручение левой половины: тот же знак", hl.rootTorsion, L / 2 * 0.15 * 0.3 + 2.0, 1e-12);
    }
    // киль: размах +z, нормаль −y (как n0 = x × sHat в VLM), боковая сила по нормали
    {
        LoadStrip s;
        s.s = 0.1; s.width = 0.2; s.chord = 0.15;
        s.eSpan = {0, 0, 1}; s.eNormal = {0, -1, 0}; s.eChord = {1, 0, 0};
        s.axisPoint = s.forcePoint = {0.0375, 0, 0.1};
        s.force = {0, -10, 0};
        HalfLoads h = integrateHalf({s}, {}, {0.0375, 0, 0});
        T::rel("киль: перерезывающая по нормали", h.rootShear, 10, 1e-12);
        T::rel("киль: изгиб «конец к нормали» > 0", h.rootBending, 10 * 0.1, 1e-12);
    }
}

void testStation() {
    VT_SECTION("Нагрузки на станции у борта (loadsAtStation)");
    const double L = 100, sHalf = 1.5;
    const int N = 37;
    std::vector<LoadStrip> st;
    for (int i = 0; i < N; ++i) st.push_back(strip(sHalf * i / N, sHalf * (i + 1) / N, 0.3, 0.25, {0, 0, L / 2 / N}));
    const double w = L / 2 / sHalf;
    for (double s0 : {0.0, 0.11, 0.4321, 1.2}) {
        StationLoads a = loadsAtStation(st, {}, s0);
        T::rel("равномерная: изгиб на станции " + std::to_string(s0) + " = w(s − s0)²/2", a.bending, w * std::pow(sHalf - s0, 2) / 2, 1e-9);
        T::rel("равномерная: перерезывающая на станции = w(s − s0)", a.shear, w * (sHalf - s0), 1e-9);
    }
    HalfLoads h = integrateHalf(st, {}, {0.075, 0, 0});
    StationLoads m = loadsAtStation(st, {}, h.s[5]);
    T::rel("станция в середине полосы = значение integrateHalf", m.bending, h.bending[5], 1e-12);
    PointLoad pm;
    pm.s = 0.3; pm.point = {0.075, 0.3, 0}; pm.force = {0, 0, -5};
    T::rel("точечная нагрузка внутри станции не учитывается", loadsAtStation(st, {pm}, 0.35).bending,
           w * std::pow(sHalf - 0.35, 2) / 2, 1e-9);
    T::rel("точечная нагрузка снаружи станции: −5·(0.3 − 0.2)", loadsAtStation(st, {pm}, 0.2).bending,
           w * std::pow(sHalf - 0.2, 2) / 2 - 5 * 0.1, 1e-9);
}

void testVn() {
    VT_SECTION("Диаграмма V–n и порыв по Пратту (ручной расчёт)");
    // m 16.68 кг, S 0.95 м², c 0.322 м, a 5.0 1/рад, ρ 1.225, VC 25, VD 31.25 м/с EAS, CLmax 1.3, CLmin −0.6
    // W/S = 16.68·9.80665/0.95 = 172.184 Н/м²; μg = 2·172.184/(1.225·0.322·5·9.80665) = 17.8049
    // kg = 0.88·17.8049/(5.3 + 17.8049) = 0.678138
    // Δn(VC) = 0.678138·1.225·15.24·25·5/(2·172.184) = 4.59543; Δn(VD) = …·7.62·31.25… = 2.87214
    // VS1 = √(2·163.575/(1.225·0.95·1.3)) = 14.7052; VA = VS1·√3.8 = 28.6658; VS− = 21.6455; VG = 26.5102
    VnInput in;
    in.mass = 16.68; in.S = 0.95; in.meanChord = 0.322; in.CLalpha = 5.0; in.rho = 1.225;
    in.VC = 25; in.VD = 31.25; in.CLmax = 1.3; in.CLmin = -0.6;
    double mu = 0, k = 0;
    const double dn = prattDeltaN(in, 25, 15.24, &mu, &k);
    T::rel("μg", mu, 17.80494, 1e-6);
    T::rel("kg", k, 0.6781384, 1e-6);
    T::rel("Δn порыва при VC", dn, 4.595431, 1e-6);
    VnResult r = vnDiagram(in);
    T::rel("Пратт: n+ при VC без ограничения", r.prattCpos, 5.595431, 1e-6);
    T::rel("Пратт: n− при VC без ограничения", r.prattCneg, -3.595431, 1e-6);
    T::rel("Пратт: n+ при VD (Ude/2)", r.prattDpos, 3.872145, 1e-6);
    T::rel("Пратт: n− при VD", r.prattDneg, -1.872145, 1e-6);
    // ограничение линией сваливания: n ≤ (V/VS1)², n ≥ −(V/VS−)²
    // при VC 25: (25/14.70523)² = 2.890256 < 5.595 — порыв упирается в CLmax; −(25/21.64551)² = −1.333964 > −3.595
    // при VD 31.25: (31.25/14.70523)² = 4.516025 > 3.872 — не ограничен; −(31.25/21.64551)² = −2.084319 < −1.872 — не ограничен
    T::rel("порыв + при VC ограничен CLmax: (VC/VS1)²", r.nGustCpos, 2.890256, 1e-6);
    T::rel("порыв − при VC ограничен CLmin: −(VC/VS−)²", r.nGustCneg, -1.333964, 1e-6);
    T::rel("порыв + при VD не ограничен", r.nGustDpos, 3.872145, 1e-6);
    T::rel("порыв − при VD не ограничен", r.nGustDneg, -1.872145, 1e-6);
    T::truth("признак «порыв упирается в CLmax»", r.gustStallLimited);
    // VB: (V/VS1)² = 1 + k·V, k = 4.595431/25 = 0.1838172 → VB = VS1²·(k + √(k² + 4/VS1²))/2 = 44.59807
    T::rel("VB — пересечение линии порыва с линией сваливания", r.VB, 44.59807, 1e-6);
    T::rel("VS1", r.VS1, 14.70523, 1e-6);
    T::rel("VA = VS1·√n+", r.VA, 28.66577, 1e-6);
    T::rel("VA по CS-VLA 335(c) = min(VA, VC) = VC 25", r.VAdesign, 25, 1e-12);
    T::rel("VS−", r.VSneg, 21.64551, 1e-6);
    T::rel("VG", r.VG, 26.51023, 1e-6);
    T::rel("расчётная n+ = max(3.8, 2.890, 3.872)", r.nDesignPos, 3.872145, 1e-6);
    T::rel("расчётная n− = min(−1.5, −1.334, −1.872)", r.nDesignNeg, -1.872145, 1e-6);
    T::truth("кривая манёвра: начало (0, 0), точка (VD, 3.8)", r.maneuver.points.size() > 20 &&
                                                                  std::fabs(r.maneuver.points[25].x - 31.25) < 1e-12 &&
                                                                  std::fabs(r.maneuver.points[25].y - 3.8) < 1e-12);
    T::rel("линия порыва vn_gust_pos при VC — по Пратту", r.gustPos.points[1].y, 5.595431, 1e-6);
    {   // VC 50 > VB 44.6: порыв не ограничен; Δn = 0.1838172·50 = 9.19086; при VD 62.5: 2.872145·2 = 5.74429
        VnInput h = in;
        h.VC = 50; h.VD = 62.5;
        VnResult q = vnDiagram(h);
        T::rel("VC 50 > VB: n+ порыва = Пратт 10.19086", q.nGustCpos, 10.19086, 1e-6);
        T::rel("VC 50: n− порыва ограничен CLmin −(50/21.64551)² = −5.335858", q.nGustCneg, -5.335858, 1e-6);
        T::rel("VC 50: VA по 335(c) = VS1·√3.8", q.VAdesign, 28.66577, 1e-6);
        T::rel("VC 50: расчётная n+ = 10.19086", q.nDesignPos, 10.19086, 1e-6);
    }
    // высота 1000 м (ρ 1.11164): μg растёт, kg 0.692845, Δn(VC) 4.69509
    in.rho = 1.111642;
    T::rel("Δn порыва при VC на 1000 м", prattDeltaN(in, 25, 15.24), 4.695094, 1e-6);
}

// ---------------------------------------------------------------------------------------------
class Reg final : public SolverRegistry {
public:
    void add(const SolverInfo& info, SolverFactory f) override { items_[info.id] = {info, std::move(f)}; }
    void setAirfoilAnalyzer(std::shared_ptr<IAirfoilAnalyzer> a) override { af_ = std::move(a); }
    std::shared_ptr<IAirfoilAnalyzer> airfoilAnalyzer() const override { return af_; }
    std::vector<SolverInfo> list() const override {
        std::vector<SolverInfo> v;
        for (const auto& [k, it] : items_) v.push_back(it.first);
        return v;
    }
    std::unique_ptr<ISolver> create(const std::string& id) const override {
        auto it = items_.find(id);
        return it == items_.end() ? nullptr : it->second.second();
    }
    std::map<std::string, std::pair<SolverInfo, SolverFactory>> items_;
    std::shared_ptr<IAirfoilAnalyzer> af_;
};

WingSection section(double x, double y, double z, double chord, const std::string& af) {
    WingSection s;
    s.leadingEdge = {x, y, z};
    s.chord = chord;
    s.airfoil.name = af;
    return s;
}
MassItem pointMass(const std::string& name, double m, const Vec3& p) {
    MassItem mi;
    mi.name = name;
    mi.mass = m;
    mi.position = p;
    return mi;
}

double sc(const PointResult& pr, const std::string& k) {
    auto it = pr.scalars.find(k);
    return it == pr.scalars.end() ? std::nan("") : it->second;
}

void testSolver() {
    VT_SECTION("Решатель loads через реестр: прямоугольное крыло λ 8 (b 2 м, c 0.25 м)");
    Reg reg;
    registerLoads(reg);
    auto s = reg.create("loads");
    T::truth("loads зарегистрирован", s != nullptr);
    if (!s) return;
    T::truth("loads: CapLoads", (s->info().capabilities & CapLoads) != 0);
    Aircraft ac;
    ac.refArea = 0.5; ac.refChord = 0.25; ac.refSpan = 2; ac.refPoint = {0.5625, 0, 0};
    LiftingSurface w;
    w.id = "wing";
    w.role = SurfaceRole::Wing;
    w.sections = {section(0.5, 0, 0, 0.25, "NACA 0012"), section(0.5, 1.0, 0, 0.25, "NACA 0012")};
    ac.surfaces.push_back(w);
    FlightCondition fc;
    fc.airspeed = 20;
    fc.alphaDeg = 4;
    ProgressSink sink;
    PointResult pr = s->solvePoint(ac, fc, {{"vn", "0"}, {"viscous", "0"}}, sink);
    T::truth("точка без ошибок", pr.status == Status::Ok);
    for (const auto& m : pr.messages)
        if (m.level == Message::Level::Error) std::printf("    %s\n", m.text.c_str());
    const double Fz = pr.byComponent.count("wing") ? pr.byComponent.at("wing").force.z : std::nan("");
    const double qR = sc(pr, "loads_root_shear_N_wing"), qL = sc(pr, "loads_root_shear_N_wing_left");
    T::rel("Q корня правой + левой = Fz крыла VLM", qR + qL, Fz, 1e-6);
    const double bR = sc(pr, "loads_root_bending_Nm_wing"), bL = sc(pr, "loads_root_bending_Nm_wing_left");
    T::rel("симметрия: изгиб левой = правой", bL, bR, 1e-6);
    T::within("корневой изгиб / (L/2·b/2) между эллипсом 0.424 и прямоугольником 0.5", bR / (0.5 * Fz * 1.0), 0.424, 0.5);
    // независимо: Σ (cl·q·c·w)·y по SpanLoad — подъёмная сила по Cl полос, другой путь данных
    {
        double Mi = 0, Li = 0;
        const double q = 0.5 * fc.atm.rho * fc.airspeed * fc.airspeed;
        for (const auto& L : pr.spanLoads) {
            if (L.surfaceId != "wing") continue;
            // трапеции по y: l(y) = cl·q·c, у корня — значение первой полосы, на конце (y = 1) — 0
            std::vector<double> ys{0.0}, ls;
            for (std::size_t i = 0; i < L.y.size(); ++i) ys.push_back(L.y[i]);
            ys.push_back(1.0);
            ls.push_back(L.cl.front() * q * L.chord.front());
            for (std::size_t i = 0; i < L.y.size(); ++i) ls.push_back(L.cl[i] * q * L.chord[i]);
            ls.push_back(0.0);
            for (std::size_t i = 0; i + 1 < ys.size(); ++i) {
                const double dy = ys[i + 1] - ys[i];
                Li += 0.5 * (ls[i] + ls[i + 1]) * dy;
                Mi += 0.5 * (ls[i] * ys[i] + ls[i + 1] * ys[i + 1]) * dy;
            }
            T::truth("SpanLoad крыла: заполнены shear/bending/torsion", L.shear.size() == L.y.size() &&
                                                                          L.bendingMoment.size() == L.y.size() &&
                                                                          L.torsion.size() == L.y.size());
            if (!L.bendingMoment.empty()) T::truth("изгиб убывает к концу", std::fabs(L.bendingMoment.back()) < std::fabs(L.bendingMoment.front()));
        }
        T::rel("корневой изгиб = Σ cl·q·c·Δy·y (по Cl полос)", bR, Mi, 0.03);
        T::rel("подъёмная сила половины по Cl полос = Q корня", Li, qR, 0.03);
    }
    T::truth("линии loads_bending:wing есть", [&] {
        for (const auto& l : pr.lines) if (l.name == "loads_bending:wing" && l.points.size() == l.scalar.size() && l.points.size() > 5) return true;
        return false;
    }());

    // разгрузка массой: 1 кг в крыле на y 0.8, 3 кг в центре; n = 2 подбором α
    VT_SECTION("Разгрузка массой и перегрузка");
    Aircraft am = ac;
    am.masses = {pointMass("центр", 3.0, {0.5625, 0, 0}), pointMass("мотор на крыле", 1.0, {0.5625, 0.8, 0})};
    std::map<std::string, std::string> o{{"vn", "0"}, {"viscous", "0"}, {"n", "2"}, {"mode", "alpha"}};
    PointResult pa = s->solvePoint(am, fc, o, sink);
    o["massRelief"] = "none";
    PointResult pn = s->solvePoint(am, fc, o, sink);
    const double nz = sc(pa, "loads_nz");
    T::rel("mode alpha: перегрузка n (по нормали к траектории) = 2", sc(pa, "loads_n"), 2.0, 1e-3);
    // разгрузка идёт от полного вектора внешних сил; по оси z аппарата это n_z = n·cosα + (D/W)·sinα
    T::rel("масса на крыле отнесена к правой половине", sc(pa, "loads_relief_mass_kg_wing"), 1.0, 1e-12);
    T::near("на левой массы нет", sc(pa, "loads_relief_mass_kg_wing_left"), 0, 1e-12);
    T::rel("разгрузка изгиба = n_z·m·g·s (s 0.8 м)", sc(pn, "loads_root_bending_Nm_wing") - sc(pa, "loads_root_bending_Nm_wing"),
           nz * 1.0 * g0 * 0.8, 1e-6);
    T::rel("разгрузка перерезывающей = n_z·m·g", sc(pn, "loads_root_shear_N_wing") - sc(pa, "loads_root_shear_N_wing"),
           nz * 1.0 * g0, 1e-6);
    T::rel("расчётный изгиб = 1.5 × эксплуатационный", sc(pa, "loads_root_bending_ultimate_Nm_wing"),
           1.5 * sc(pa, "loads_root_bending_Nm_wing"), 1e-12);

    // V–n из решателя: CLα прямоугольного крыла λ 8 — теория несущей поверхности 4.5852 1/рад
    // (tests/benchmarks/lifting_surface.json, rect AR 8; допуск сетки по умолчанию там же — 3 %)
    std::map<std::string, std::string> ov{{"viscous", "0"}, {"CLmax", "1.2"}, {"CLmin", "-0.8"}, {"VC", "20"}};
    PointResult pv = s->solvePoint(am, fc, ov, sink);
    const double a = sc(pv, "vn_CLalpha_per_rad");
    T::rel("CLα крыла λ 8 / несущая поверхность 4.5852", a, 4.5852, 0.03);
    VnInput in;
    in.mass = 4.0; in.S = 0.5; in.meanChord = 0.25; in.CLalpha = a; in.rho = fc.atm.rho; in.VC = 20; in.VD = 25;
    in.CLmax = 1.2; in.CLmin = -0.8;
    T::rel("Пратт при VC из решателя = 1 + Δn", sc(pv, "vn_n_gust_VC_pos_pratt"), 1 + prattDeltaN(in, 20, 15.24), 1e-9);
    T::rel("порыв при VC из решателя = min(Пратт, (VC/VS1)²)", sc(pv, "vn_n_gust_VC_pos"),
           std::min(1 + prattDeltaN(in, 20, 15.24), std::pow(20 / sc(pv, "vn_VS1_EAS"), 2)), 1e-9);
    T::rel("расчётная n+ из решателя = max(n+, порывы)", sc(pv, "vn_n_design_pos"),
           std::max({3.8, sc(pv, "vn_n_gust_VC_pos"), sc(pv, "vn_n_gust_VD_pos")}), 1e-12);
    T::truth("линия vn_maneuver есть", [&] {
        for (const auto& l : pv.lines) if (l.name == "vn_maneuver") return true;
        return false;
    }());
    // n = design — расчёт на расчётной перегрузке V–n
    std::map<std::string, std::string> od = ov;
    od["n"] = "design";
    od["mode"] = "alpha";
    // n больше CLmax-линии при этой скорости недостижимо: NotConverged
    {
        std::map<std::string, std::string> ox{{"vn", "0"}, {"n", "9"}, {"mode", "alpha"}};
        PointResult px = s->solvePoint(am, fc, ox, sink);
        T::truth("n 9 при 20 м/с (CL 2.9, вязкая поляра) недостижима: NotConverged", px.status == Status::NotConverged);
    }
    FlightCondition f40 = fc;
    f40.airspeed = 40;  // та же V–n (VC задана опцией), нагрузки при 40 м/с: нужное CL 0.6
    PointResult pd = s->solvePoint(am, f40, od, sink);
    // n = design — огибающая V–n при скорости точки; 40 м/с выше VD 25 — там действует точка порыва VD
    T::rel("n = design при 40 м/с: n = огибающая V–n", sc(pd, "loads_n"), sc(pd, "loads_n_target"), 3e-3);
    T::truth("n = design при 40 м/с: Ok", pd.status == Status::Ok);
    {
        VnInput vi;
        vi.mass = 4; vi.S = 0.5; vi.meanChord = 0.25; vi.CLalpha = sc(pv, "vn_CLalpha_per_rad"); vi.rho = fc.atm.rho;
        vi.VC = 20; vi.VD = 25; vi.CLmax = 1.2; vi.CLmin = -0.8;
        VnResult vr = vnDiagram(vi);
        const double V40 = 40 * std::sqrt(fc.atm.rho / 1.225);
        T::rel("огибающая при 40 м/с = max(n+, порыв VD) за VD → порыв VD", vnEnvelope(vi, vr, V40, true), vr.prattDpos, 1e-12);
        // при 20 м/с (= VC) огибающая упирается в CLmax: (20/VS1)²
        PointResult p20 = s->solvePoint(am, fc, od, sink);
        T::rel("n = design при VC 20: цель = (VC/VS1)² (порыв упирается в CLmax)", sc(p20, "loads_n_target"),
               std::pow(20 * std::sqrt(fc.atm.rho / 1.225) / vr.VS1, 2), 1e-9);
        T::rel("n = design при VC 20: достигнута", sc(p20, "loads_n"), sc(p20, "loads_n_target"), 3e-3);
        std::map<std::string, std::string> odn = od;
        odn["n"] = "design-";
        PointResult pneg = s->solvePoint(am, fc, odn, sink);
        T::rel("n = design- при 20: цель = max(−(V/VS−)², min(n−, порыв−))", sc(pneg, "loads_n_target"),
               vnEnvelope(vi, vr, 20 * std::sqrt(fc.atm.rho / 1.225), false), 1e-9);
        T::rel("n = design- при 20: достигнута", sc(pneg, "loads_n"), sc(pneg, "loads_n_target"), 5e-3);
    }
    // замечание при малом допуске
    std::map<std::string, std::string> ol = o;
    ol["massRelief"] = "auto";
    ol["maxRootBending_Nm"] = "1";
    PointResult pl = s->solvePoint(am, fc, ol, sink);
    bool found = false;
    for (const auto& f : pl.findings) found = found || f.code == "root_bending_over_limit";
    T::truth("замечание root_bending_over_limit", found);
    {   // масса внутри фюзеляжа у корня крыла (y 0.03 при полуширине 0.06) — не на крыле
        Aircraft af = am;
        Body f;
        f.id = "fuselage";
        for (double x : {0.0, 0.4, 0.9, 1.3}) {
            BodyStation b;
            b.x = x; b.halfWidth = 0.06; b.zTop = 0.06; b.zBottom = -0.06;
            f.stations.push_back(b);
        }
        af.bodies.push_back(f);
        af.masses.push_back(pointMass("АКБ в фюзеляже", 0.5, {0.56, 0.03, 0}));
        PointResult pf = s->solvePoint(af, fc, {{"vn", "0"}, {"viscous", "0"}, {"n", "2"}, {"mode", "alpha"}, {"rootStation", "body"}}, sink);
        T::rel("масса в фюзеляже не отнесена к крылу (на правой только 1 кг)", sc(pf, "loads_relief_mass_kg_wing"), 1.0, 1e-12);
        T::near("масса в фюзеляже пропущена", sc(pf, "loads_masses_inside_fuselage_skipped"), 1, 0);
        T::rel("rootStation=body: станция = полуширина фюзеляжа 0.06", sc(pf, "loads_station_s_m_wing"), 0.06, 1e-12);
        T::truth("изгиб у борта меньше корневого", sc(pf, "loads_station_bending_Nm_wing") < sc(pf, "loads_root_bending_Nm_wing"));
    }
    // ротор на крыле (rotorMounts): приращение корневого изгиба = x-компонента (r_втулки × F + M_втулки)
    VT_SECTION("Ротор на крыле и балансировка при n = 2");
    {
        Aircraft ar = am;
        Rotor r;
        r.id = "lift";
        r.hub = {0.6, 0.6, 0.05};
        r.thrustAxisCruise = {0, 0, 1};
        r.tiltPivot = r.hub;
        r.tiltMinDeg = r.tiltMaxDeg = 0;
        r.diameter = 0.3;
        r.pitchInch = 5;
        ar.rotors.push_back(r);
        FlightCondition fr = fc;
        fr.airspeed = 15;
        fr.rotors["lift"].rpm = 6000;
        std::map<std::string, std::string> o0{{"vn", "0"}, {"viscous", "0"}, {"massRelief", "none"}, {"slipstream", "0"},
                                              {"rotorMounts", "none"}};
        PointResult p0 = s->solvePoint(ar, fr, o0, sink);
        o0["rotorMounts"] = "lift:wing";
        PointResult p1 = s->solvePoint(ar, fr, o0, sink);
        o0.erase("rotorMounts");  // по умолчанию auto
        PointResult pa1 = s->solvePoint(ar, fr, o0, sink);
        T::rel("rotorMounts auto = явное lift:wing (изгиб)", sc(pa1, "loads_root_bending_Nm_wing"), sc(p1, "loads_root_bending_Nm_wing"), 1e-12);
        T::near("auto: закреплён 1 ротор", sc(pa1, "loads_rotors_mounted"), 1, 0);
        T::truth("ротор посчитан", p1.rotors.size() == 1 && p1.rotors[0].thrust > 1);
        if (p1.rotors.size() == 1) {
            const Wrench& hw = p1.rotors[0].hubLoads;
            const Vec3 F = hw.force;
            const Vec3 Mh = hw.moment - (r.hub - hw.ref).cross(F);
            const double expect = r.hub.y * F.z - r.hub.z * F.y + Mh.x;
            T::rel("ротор на крыле: Δ корневого изгиба = (r × F + M_втулки)·x", sc(p1, "loads_root_bending_Nm_wing") -
                   sc(p0, "loads_root_bending_Nm_wing"), expect, 1e-6);
            T::rel("ротор на крыле: Δ перерезывающей = F·z", sc(p1, "loads_root_shear_N_wing") - sc(p0, "loads_root_shear_N_wing"),
                   F.z, 1e-6);
        }
        bool hint = false;
        for (const auto& m : pa1.messages) hint = hint || m.text.find("lift:wing") != std::string::npos;
        T::truth("auto: сообщение, какие роторы закреплены", hint);
        // Rotor.mountedOn (контракт v0.6) имеет приоритет над геометрией
        {
            Aircraft af = ar;
            af.rotors[0].hub = af.rotors[0].tiltPivot = {-1.0, 0.6, 0.05};  // 6,4 хорды перед осью: по геометрии не крепится
            FlightCondition ff = fr;
            PointResult g0 = s->solvePoint(af, ff, o0, sink);  // auto, mountedOn пусто
            T::near("mountedOn пусто, ротор далеко: auto не крепит", sc(g0, "loads_rotors_mounted"), 0, 0);
            af.rotors[0].mountedOn = "wing";
            PointResult g1 = s->solvePoint(af, ff, o0, sink);
            T::near("mountedOn = wing: ротор закреплён без геометрии", sc(g1, "loads_rotors_mounted"), 1, 0);
            std::map<std::string, std::string> oe = o0;
            oe["rotorMounts"] = "lift:wing";
            PointResult g2 = s->solvePoint(af, ff, oe, sink);
            T::rel("mountedOn = wing равно явному lift:wing (изгиб)", sc(g1, "loads_root_bending_Nm_wing"),
                   sc(g2, "loads_root_bending_Nm_wing"), 1e-12);
            bool fieldMsg = false;
            for (const auto& m : g1.messages) fieldMsg = fieldMsg || m.text.find("mountedOn: lift:wing") != std::string::npos;
            T::truth("auto: сообщение о креплении по mountedOn", fieldMsg);
            // mountedSide = −1 при втулке справа: нагрузка идёт на левую половину
            af.rotors[0].mountedSide = -1;
            PointResult g3 = s->solvePoint(af, ff, o0, sink);
            T::rel("mountedSide −1: левая половина получает то, что правая при +1",
                   sc(g3, "loads_root_shear_N_wing_left") - sc(g0, "loads_root_shear_N_wing_left"),
                   sc(g1, "loads_root_shear_N_wing") - sc(g0, "loads_root_shear_N_wing"), 1e-9);
            T::truth("mountedSide −1: нагрузка левой изменилась (ротор есть)",
                     std::fabs(sc(g3, "loads_root_shear_N_wing_left") - sc(g0, "loads_root_shear_N_wing_left")) > 1);
            T::rel("mountedSide −1: правая без ротора", sc(g3, "loads_root_shear_N_wing"), sc(g0, "loads_root_shear_N_wing"), 1e-12);
            // mountedOn на несуществующую поверхность: ошибка, а не молчаливый откат к геометрии
            Aircraft ag = ar;
            ag.rotors[0].mountedOn = "нет_такой";
            PointResult g4 = s->solvePoint(ag, fr, o0, sink);
            T::truth("mountedOn на несуществующую поверхность — Error", g4.status == Status::Error);
        }
        // масса на штанге (между втулкой и крылом) и мотор rotor:lift относятся к правой половине
        Aircraft ab = ar;
        MassItem mot = pointMass("мотор", 0.2, r.hub);
        mot.attachedTo = "rotor:lift";
        ab.masses.push_back(mot);
        ab.masses.push_back(pointMass("штанга", 0.1, {0.58, 0.6, 0.03}));   // на отрезке втулка → упругая ось крыла
        ab.masses.push_back(pointMass("не на штанге", 0.1, {0.2, 0.3, 0.3}));
        std::map<std::string, std::string> om{{"vn", "0"}, {"viscous", "0"}, {"slipstream", "0"}};
        PointResult pm = s->solvePoint(ab, fr, om, sink);
        T::rel("масса мотора и штанги — на правой половине (1 + 0.2 + 0.1 кг)", sc(pm, "loads_relief_mass_kg_wing"), 1.3, 1e-12);
    }
    {
        Aircraft ct = am;
        LiftingSurface h;
        h.id = "htail";
        h.role = SurfaceRole::HorizontalTail;
        h.sections = {section(1.25, 0, 0.05, 0.15, "NACA 0012"), section(1.25, 0.3, 0.05, 0.15, "NACA 0012")};
        ControlSurface el;
        el.name = "elevator";
        el.hingeChordFrac = 0.7;
        h.controls.push_back(el);
        ct.surfaces.push_back(h);
        ct.masses = {pointMass("всё", 4.0, {0.55, 0, 0})};
        // без тяги балансировка ΣFx = 0 невозможна — решатель сам переходит на mode alpha
        PointResult pg = s->solvePoint(ct, fc, {{"vn", "0"}, {"n", "2"}}, sink);
        T::rel("планер, n = 2: mode alpha вместо trim, n = 2", sc(pg, "loads_n"), 2.0, 1e-3);
        Rotor p;  // толкающий винт, как в test_solvers
        p.id = "pusher";
        p.role = RotorRole::Cruise;
        p.hub = {1.05, 0, 0};
        p.thrustAxisCruise = {-1, 0, 0};
        p.tiltPivot = p.hub;
        p.tiltMinDeg = p.tiltMaxDeg = 0;
        p.diameter = 0.28;
        p.pitchInch = 7;
        ct.rotors.push_back(p);
        PointResult pt = s->solvePoint(ct, fc, {{"vn", "0"}, {"n", "2"}}, sink);
        for (const auto& m : pt.messages)
            if (m.level != Message::Level::Info) std::printf("    %s\n", m.text.c_str());
        T::truth("mode trim (по умолчанию при n > 0): сошлось", sc(pt, "trim_converged") == 1);
        T::rel("mode trim: n = 2 (допуск балансировки 0.2 % веса)", sc(pt, "loads_n"), 2.0, 3e-3);
        T::truth("mode trim: нагрузки на ГО есть", !std::isnan(sc(pt, "loads_root_bending_Nm_htail")));
    }
    // ошибки входа — статус, а не исключение
    PointResult pe = s->solvePoint(am, fc, {{"vn", "0"}, {"mode", "что"}}, sink);
    T::truth("неверный mode — Error", pe.status == Status::Error);
    PointResult pe2 = s->solvePoint(am, fc, {{"vn", "0"}, {"rotorMounts", "нет:wing"}}, sink);
    T::truth("неизвестный ротор в rotorMounts — Error", pe2.status == Status::Error);
}

}  // namespace

// Проект пользователя tilt-tri ред. 7.4: манёвр n = 3.8 при 30 м/с (V–n при VC 22 м/с). Проверка порядка величин ручной оценкой:
// корневой изгиб половины крыла без разгрузки лежит между эллипсом и прямоугольником по своей подъёмной
// силе: Q·(b/2)·[4/(3π), 1/2] от корня; разгрузка массами на крыле его уменьшает.
void testProject() {
    VT_SECTION("tilt-tri ред. 7.4: n = 3.8 при 30 м/с (выше VA 27 м/с: CL 1.2 < CLmax)");
    Aircraft ac = T::aircraftFromJson(T::loadJson(T::dataDir() + "/vtol_tilt_tri_rev7.4.vtol.json"));
    Reg reg;
    registerLoads(reg);
    auto s = reg.create("loads");
    FlightCondition fc;
    fc.airspeed = 30;
    fc.alphaDeg = 2;
    ProgressSink sink;
    std::map<std::string, std::string> o{{"vn", "1"}, {"VC", "22"}, {"n", "3.8"}, {"mode", "alpha"}, {"massRelief", "none"}};
    PointResult p = s->solvePoint(ac, fc, o, sink);
    for (const auto& m : p.messages)
        if (m.level != Message::Level::Info) std::printf("    %s\n", m.text.c_str());
    T::truth("проект: статус Ok", p.status == Status::Ok);
    T::rel("проект: n = 3.8", sc(p, "loads_n"), 3.8, 1e-3);
    const double Q = sc(p, "loads_root_shear_N_wing"), B = sc(p, "loads_root_bending_Nm_wing");
    const double semi = 1.5;
    T::within("проект: изгиб / (Q·b/2) — от эллипса 0.424 до прямоугольника 0.5 (с учётом сужения и корня в y 0)", B / (Q * semi), 0.38, 0.5);
    T::rel("проект: изгиб левой = правой", sc(p, "loads_root_bending_Nm_wing_left"), B, 1e-6);
    o["massRelief"] = "auto";
    PointResult pr = s->solvePoint(ac, fc, o, sink);
    T::truth("проект: разгрузка массами уменьшает изгиб", sc(pr, "loads_root_bending_Nm_wing") < B);
    T::near("проект: на крыле закреплены 2 передних ротора (auto), задний — нет", sc(pr, "loads_rotors_mounted"), 2, 0);
    // моторы и винты rotor:front_* (проверка №4: 2.02 кг на половину) + массы на штанге
    T::truth("проект: масса на половине ≥ 2.02 кг (роторы на крыле)", sc(pr, "loads_relief_mass_kg_wing") >= 2.02 - 1e-9);
    T::rel("проект: масса на половинах одинакова", sc(pr, "loads_relief_mass_kg_wing_left"), sc(pr, "loads_relief_mass_kg_wing"), 1e-9);
    o["rootStation"] = "body";
    PointResult ps = s->solvePoint(ac, fc, o, sink);
    T::truth("проект: изгиб у борта фюзеляжа меньше корневого", sc(ps, "loads_station_bending_Nm_wing") < sc(ps, "loads_root_bending_Nm_wing"));
    std::printf("    у борта (s %.3f м): M = %.1f Н·м, расчётный %.1f Н·м\n", sc(ps, "loads_station_s_m_wing"),
                sc(ps, "loads_station_bending_Nm_wing"), sc(ps, "loads_station_bending_ultimate_Nm_wing"));
    std::printf("    корень крыла: Q = %.1f Н, M = %.1f Н·м без разгрузки, %.1f Н·м с разгрузкой (масса на половине %.2f кг)\n",
                Q, B, sc(pr, "loads_root_bending_Nm_wing"), sc(pr, "loads_relief_mass_kg_wing"));
    std::printf("    V–n: CLα %.3f, CLmax %.2f, VS1 %.1f, VA %.1f м/с, n порыва VC %.2f / %.2f, расчётная n+ %.2f\n",
                sc(p, "vn_CLalpha_per_rad"), sc(p, "vn_CLmax"), sc(p, "vn_VS1_EAS"), sc(p, "vn_VA_EAS"),
                sc(p, "vn_n_gust_VC_pos"), sc(p, "vn_n_gust_VC_neg"), sc(p, "vn_n_design_pos"));
}

int main() {
    testIntegration();
    testStation();
    testVn();
    testSolver();
    testProject();
    return T::finish("test_loads");
}
