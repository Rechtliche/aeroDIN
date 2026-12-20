// test_solvers.cpp — решатели через реестр (как их вызывает ядро) на трёх разных схемах:
//  1) реестр: все id контракта, ключи опций по таблице CONTRACT.md «Опции решателей», анализатор профилей;
//  2) обычный самолёт (крыло + ГО + киль + толкающий винт): фокус против ручного расчёта, замечания
//     static_margin_*, балансировка в горизонтальном полёте;
//  3) квадрокоптер X: висение, баланс рыскания по направлениям вращения, запас тяги, отказ симметрии;
//  4) tilt-tri ред. 7.4: висение против листа 17 (тяга по моторам, электрическая мощность).
#include <cmath>
#include <map>
#include <set>

#include "support/check.hpp"
#include "vtol/physics/bemt.hpp"
#include "vtol/physics/trim.hpp"
#include "support/project_json.hpp"
#include "vtol/types.hpp"
#include "vtol/solver.hpp"

using namespace vtol;
namespace T = vtol::test;

namespace {

class TestRegistry final : public SolverRegistry {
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

private:
    std::map<std::string, std::pair<SolverInfo, SolverFactory>> items_;
    std::shared_ptr<IAirfoilAnalyzer> af_;
};

TestRegistry& registry() {
    static TestRegistry r;
    static bool init = false;
    if (!init) {
        physics::registerSolvers(r);
        init = true;
    }
    return r;
}

PointResult run(const std::string& id, const Aircraft& ac, const FlightCondition& fc,
                const std::map<std::string, std::string>& o) {
    auto s = registry().create(id);
    if (!s) throw std::runtime_error("нет решателя " + id);
    ProgressSink sink;
    return s->solvePoint(ac, fc, o, sink);
}

bool hasFinding(const PointResult& pr, const std::string& code) {
    for (const auto& f : pr.findings)
        if (f.code == code) return true;
    return false;
}

double scalar(const PointResult& pr, const std::string& k) {
    auto it = pr.scalars.find(k);
    return it == pr.scalars.end() ? std::nan("") : it->second;
}

WingSection section(double x, double y, double z, double chord, const std::string& airfoil) {
    WingSection s;
    s.leadingEdge = {x, y, z};
    s.chord = chord;
    s.airfoil.name = airfoil;
    return s;
}

ControlSurface control(const std::string& name, double hinge) {
    ControlSurface c;
    c.name = name;
    c.hingeChordFrac = hinge;
    c.etaStart = 0;
    c.etaEnd = 1;
    c.gainSym = 1;
    c.gainAnti = 0;
    return c;
}

MassItem pointMass(const std::string& name, double m, const Vec3& p) {
    MassItem mi;
    mi.name = name;
    mi.mass = m;
    mi.position = p;
    mi.group = "structure";
    return mi;
}

// ---------------------------------------------------------------------------------------------
// Обычный самолёт: прямоугольное крыло λ 8 (b 2 м, c 0.25 м), ГО λ 4 на плече 0.725 м, киль, толкающий винт.
constexpr double kWingC = 0.25, kWingB = 2.0, kWingX = 0.5;
constexpr double kTailC = 0.15, kTailB = 0.6, kTailX = 1.25, kTailZ = 0.05;

Aircraft conventional(double cgX) {
    Aircraft ac;
    ac.name = "обычный самолёт (тест)";
    ac.configuration = "conventional";
    ac.refArea = kWingB * kWingC;
    ac.refChord = kWingC;
    ac.refSpan = kWingB;
    ac.refPoint = {cgX, 0, 0};
    LiftingSurface w;
    w.id = "wing";
    w.role = SurfaceRole::Wing;
    w.sections = {section(kWingX, 0, 0, kWingC, "NACA 2412"), section(kWingX, kWingB / 2, 0, kWingC, "NACA 2412")};
    ac.surfaces.push_back(w);
    LiftingSurface h;
    h.id = "htail";
    h.role = SurfaceRole::HorizontalTail;
    h.sections = {section(kTailX, 0, kTailZ, kTailC, "NACA 0012"), section(kTailX, kTailB / 2, kTailZ, kTailC, "NACA 0012")};
    h.controls.push_back(control("elevator", 0.7));
    ac.surfaces.push_back(h);
    LiftingSurface v;
    v.id = "fin";
    v.role = SurfaceRole::VerticalTail;
    v.mirrorY = false;
    v.sections = {section(kTailX, 0, kTailZ, kTailC, "NACA 0012"), section(kTailX + 0.03, 0, kTailZ + 0.2, 0.12, "NACA 0012")};
    ac.surfaces.push_back(v);
    Rotor p;
    p.id = "pusher";
    p.role = RotorRole::Cruise;
    p.hub = {1.05, 0, 0};
    p.thrustAxisCruise = {-1, 0, 0};
    p.tiltPivot = p.hub;
    p.tiltMinDeg = p.tiltMaxDeg = 0;
    p.diameter = 0.28;
    p.pitchInch = 7;
    p.spin = 1;
    p.motorId = "m";
    ac.rotors.push_back(p);
    Motor m;
    m.id = "m";
    m.kv = 900;
    m.mass = 0.15;
    ac.motors.push_back(m);
    Battery b;
    b.id = "4s";
    b.nominalVoltage = 14.8;
    b.maxVoltage = 16.8;
    b.minVoltage = 13.2;
    b.energyWh = 80;
    ac.batteries.push_back(b);
    ac.masses.push_back(pointMass("всё", 3.0, {cgX, 0, 0}));
    return ac;
}

FlightCondition cruise(double V, double alphaDeg) {
    FlightCondition fc;
    fc.label = "крейсер";
    fc.airspeed = V;
    fc.alphaDeg = alphaDeg;
    return fc;
}

void testRegistry() {
    VT_SECTION("Реестр решателей (как вызывает ядро)");
    TestRegistry& r = registry();
    std::map<std::string, std::set<std::string>> keys;
    for (const auto& i : r.list())
        for (const auto& o : i.options) keys[i.id].insert(o.key);
    // таблица CONTRACT.md «Опции решателей» (v0.4/v0.5): решатель обязан объявить все эти ключи
    const std::map<std::string, std::vector<std::string>> table{
        {"panel2d", {"surface", "section", "airfoil", "Re", "Mach", "nCrit", "viscous"}},
        {"llt", {"nSpanWing", "nSpanOther", "nChord", "bodies", "viscous", "derivatives", "modes", "ref", "dragAreaExtra_m2",
                 "groundEffect"}},
        {"vlm", {"nSpanWing", "nSpanOther", "nChord", "bodies", "viscous", "derivatives", "modes", "ref", "dragAreaExtra_m2",
                 "groundEffect"}},
        {"bemt", {"nPsi", "driveEfficiency"}},
        {"coupled", {"nSpanWing", "nSpanOther", "nChord", "bodies", "viscous", "derivatives", "modes", "ref",
                     "dragAreaExtra_m2", "groundEffect", "slipstream"}},
        {"trim", {"full6", "oei", "corridor", "mass", "freeControls"}},
        // performance и uncertainty до 2026-12-16 не были в registerSolvers — ядро и GUI их не видели
        {"performance", {"vMin", "vMax", "vStep", "alphaMaxDeg", "reserve", "mass", "motorPowerMaxW", "driveEfficiency",
                         "nSpanWing", "nChord", "nPsi"}},
        {"uncertainty", {}},
        {"loads", {}},
        {"noise", {}}};
    for (const auto& [id, ks] : table) {
        T::truth("решатель " + id + " зарегистрирован", r.create(id) != nullptr);
        for (const auto& k : ks) T::truth(id + ": опция " + k + " объявлена", keys[id].count(k) == 1);
    }
    for (const auto& i : r.list()) {
        T::truth(i.id + ": есть версия и метод", !i.version.empty() && !i.method.empty());
        for (const auto& o : i.options) T::truth(i.id + "/" + o.key + ": есть подпись", !o.label.empty());
    }
    T::truth("анализатор профилей задан", r.airfoilAnalyzer() != nullptr);
    if (auto a = r.airfoilAnalyzer()) {
        Airfoil af;
        af.name = "NACA 2412";
        ProgressSink sink;
        Polar p = a->polar(af, 1e6, 0, 0, 4, 2, 9, sink);
        T::near("анализатор: 3 точки 0…4° шаг 2", static_cast<double>(p.points.size()), 3, 0);
        if (p.points.size() == 3) T::within("анализатор: Cl(4°) NACA 2412 Re 1e6 (XFOIL 0.69)", p.points[2].cl, 0.62, 0.76);
    }
    // ошибка входа не бросает исключение наружу
    Aircraft empty;
    PointResult e = run("vlm", empty, cruise(20, 2), {});
    T::truth("vlm без поверхностей: статус InvalidInput, без исключения", e.status == Status::InvalidInput);
}

void testConventional() {
    VT_SECTION("Вторая схема: обычный самолёт (крыло λ 8, ГО λ 4, киль, толкающий винт)");
    // Ручной расчёт фокуса (Etkin & Reid, гл. 2): h_n = h_ac + V_H·(a_t/a_w)·(1 − dε/dα),
    // a по Гельмбольду, dε/dα = 2a_w/(πλ) (дальнее поле; у ГО на плече 0.36 b — завышение, DATCOM ±20 %).
    auto helm = [](double A) { return 2 * vtol::kPi * A / (2 + std::sqrt(A * A + 4)); };
    const double Aw = kWingB / kWingC, At = kTailB / kTailC;
    const double aw = helm(Aw), at = helm(At);
    const double de = 2 * aw / (vtol::kPi * Aw);
    const double lt = (kTailX + 0.25 * kTailC) - (kWingX + 0.25 * kWingC);
    const double VH = (kTailB * kTailC * lt) / (kWingB * kWingC * kWingC);
    const double hn = 0.25 + VH * (at / aw) * (1 - de);
    const double xnpHand = kWingX + hn * kWingC;
    // с dε/dα −20 % (ближнее поле) — верхняя оценка
    const double xnpHandHi = kWingX + (0.25 + VH * (at / aw) * (1 - 0.8 * de)) * kWingC;
    const std::map<std::string, std::string> opt{{"derivatives", "1"}, {"bodies", "0"}};
    PointResult a = run("vlm", conventional(0.58), cruise(20, 2), opt);
    T::truth("vlm: статус Ok", a.status == Status::Ok);
    const double xnp = scalar(a, "Xnp_m");
    std::printf("   фокус: VLM %.4f м, ручной %.4f…%.4f м (dε/dα %.3f…%.3f)\n", xnp, xnpHand, xnpHandHi, de, 0.8 * de);
    T::within("фокус VLM в коридоре ручного расчёта ± 0.03 САХ", xnp, xnpHand - 0.03 * kWingC, xnpHandHi + 0.03 * kWingC);
    T::truth("производные посчитаны", a.derivatives.has_value());
    if (a.derivatives) {
        const auto& d = *a.derivatives;
        // CLα самолёта ≈ a_w + a_t·S_t/S·(1 − dε/dα), ±8 % (интерференция, ηt)
        const double cla = aw + at * (kTailB * kTailC) / (kWingB * kWingC) * (1 - 0.9 * de);
        T::rel("CLα самолёта против ручного расчёта", d.CLa, cla, 0.08);
        T::truth("Cmα < 0 при ЦТ перед фокусом", d.Cma < 0);
        T::truth("Cnβ > 0 (киль)", d.Cnb > 0);
        T::truth("Cmq < 0 (демпфирование тангажа)", d.Cmq < 0);
        T::truth("Clp < 0 (демпфирование крена)", d.Clp < 0);
        // запас = (Xnp − x_cg)/САХ: определение контракта
        T::near("запас по определению (Xnp − Xcg)/c", d.staticMarginMac, (xnp - 0.58) / kWingC, 1e-9);
        T::near("запас = −Cmα/CLα (CONTRACT, производные относительно ЦТ)", d.staticMarginMac, -d.Cma / d.CLa, 1e-9);
    }
    T::truth("ЦТ впереди фокуса на ≥ 5 % САХ: замечаний по запасу нет",
             !hasFinding(a, "static_margin_negative") && !hasFinding(a, "static_margin_low"));
    PointResult b = run("vlm", conventional(xnp + 0.01), cruise(20, 2), opt);
    T::truth("ЦТ за фокусом: замечание static_margin_negative", hasFinding(b, "static_margin_negative"));
    PointResult c = run("vlm", conventional(xnp - 0.02 * kWingC), cruise(20, 2), opt);
    T::truth("запас 2 % САХ: замечание static_margin_low", hasFinding(c, "static_margin_low"));
    T::near("фокус не зависит от ЦТ", scalar(b, "Xnp_m"), xnp, 1e-3);

    // балансировка в горизонтальном полёте 20 м/с, ЦТ 0.58 (запас ~10 % САХ)
    PointResult t = run("trim", conventional(0.58), cruise(20, 0), {});
    T::truth("балансировка сошлась", scalar(t, "trim_converged") == 1);
    T::truth("балансировка выполнима", scalar(t, "trim_feasible") == 1);
    const double q = 0.5 * t.condition.atm.rho * 400, W = 3.0 * 9.80665;
    const double clReq = W / (q * kWingB * kWingC);
    // CL поверхностей (тяга винта почти горизонтальна): ±4 %
    T::rel("CL балансировки = W/(qS)", t.coeffs.CL, clReq, 0.04);
    T::within("α балансировки, град", scalar(t, "trim_alpha_deg"), -4, 6);
    T::within("руль высоты, град", scalar(t, "trim_elevator_sym_deg"), -15, 15);
    T::near("крейсер: несошедшихся полос VLM нет", scalar(t, "vlm_unconverged_strips"), 0, 0);
    const double rpm = scalar(t, "trim_rpm_pusher");
    T::within("обороты толкающего винта, об/мин", rpm, 1000, 13000);
    if (!t.rotors.empty()) {
        // баланс по оси полёта: тяга винта = сопротивление планера (все части, кроме роторов) + W·sin θ·…
        // в горизонтальном полёте θ = α, поток в осях геометрии (x назад, z вверх): v̂ = (cos α, 0, sin α)
        const double al = vtol::kPi / 180 * scalar(t, "trim_alpha_deg");
        const Vec3 vh{std::cos(al), 0, std::sin(al)};
        double D = 0;
        for (const auto& [id, w] : t.byComponent)
            if (id.rfind("rotor:", 0) != 0) D += w.force.dot(vh);
        std::printf("   сопротивление планера %.3f Н (CD %.4f), тяга винта %.3f Н\n", D, D / (q * kWingB * kWingC),
                    t.rotors[0].thrust);
        T::within("CD планера без фюзеляжа (крыло + оперение)", D / (q * kWingB * kWingC), 0.008, 0.03);
        T::rel("тяга винта = сопротивление планера", t.rotors[0].thrust * std::cos(al), D, 0.05);
        // coeffs — с винтами (в балансе CD ≈ 0), airframe_CD — планер без винтов (= сумма компонентов)
        const double qS = q * kWingB * kWingC;
        T::near("airframe_CD = сопротивление компонентов без роторов / qS", scalar(t, "airframe_CD"), D / qS, 1e-3);
        T::near("coeffs.CD с винтами в балансе ≈ 0 (тяга = сопротивление)", t.coeffs.CD, 0, 0.002);
        T::truth("CDp ≥ 0 (профильное планера, без тяги)", t.coeffs.CDp >= 0);
    }
}

// ---------------------------------------------------------------------------------------------
Aircraft quad(bool balancedSpins, double kv) {
    Aircraft ac;
    ac.name = "квадрокоптер X (тест)";
    ac.configuration = "quad-x";
    const double arm = 0.25 / std::sqrt(2.0);
    struct P { const char* id; double x, y; int spin; };
    // вид сверху: передний правый и задний левый CW, остальные CCW (spin −1 = CW для смотрящего по тяге)
    const P ps[4] = {{"fr", -arm, arm, 1}, {"fl", -arm, -arm, -1}, {"rl", arm, -arm, 1}, {"rr", arm, arm, -1}};
    for (const auto& p : ps) {
        Rotor r;
        r.id = p.id;
        r.role = RotorRole::Lift;
        r.hub = {p.x, p.y, 0.03};
        r.thrustAxisCruise = {0, 0, 1};
        r.tiltPivot = r.hub;
        r.tiltMinDeg = r.tiltMaxDeg = 0;
        r.diameter = 0.254;
        r.pitchInch = 4.5;
        r.spin = balancedSpins ? p.spin : 1;
        r.motorId = "m";
        ac.rotors.push_back(r);
    }
    Motor m;
    m.id = "m";
    m.kv = kv;
    ac.motors.push_back(m);
    Battery b;
    b.id = "4s";
    b.nominalVoltage = 14.8;
    b.maxVoltage = 16.8;
    ac.batteries.push_back(b);
    ac.masses.push_back(pointMass("всё", 1.5, {0, 0, 0}));
    ac.refPoint = {0, 0, 0};
    return ac;
}

FlightCondition hover(const Aircraft& ac, double tiltDeg) {
    FlightCondition fc;
    fc.label = "висение";
    for (const auto& r : ac.rotors) fc.rotors[r.id].tiltDeg = tiltDeg;
    return fc;
}

void testQuad() {
    VT_SECTION("Вторая схема: квадрокоптер X 1.5 кг, винты 10×4.5");
    Aircraft ac = quad(true, 920);
    PointResult t = run("trim", ac, hover(ac, 0), {{"full6", "1"}});
    T::truth("висение: балансировка сошлась", scalar(t, "trim_converged") == 1);
    T::truth("висение: выполнима", scalar(t, "trim_feasible") == 1);
    const double W = 1.5 * 9.80665;
    double sumT = 0, rmin = 1e9, rmax = 0, Pshaft = 0;
    for (const auto& r : t.rotors) {
        sumT += r.thrust;
        rmin = std::min(rmin, r.rpm);
        rmax = std::max(rmax, r.rpm);
        Pshaft += r.power;
    }
    T::near("роторов в результате", static_cast<double>(t.rotors.size()), 4, 0);
    T::rel("ΣT = W", sumT, W, 0.01);
    // осевой поток: нагрузка осесимметрична — ни боковой силы, ни момента от смещения тяги
    double hMax = 0;
    for (const auto& r : t.rotors) hMax = std::max({hMax, std::abs(r.hubLoads.force.x), std::abs(r.hubLoads.force.y)});
    T::near("висение: H- и Y-силы роторов, Н", hMax, 0, 1e-9);
    T::rel("обороты одинаковы (симметрия)", rmin, rmax, 0.01);
    // момент рыскания уравновешен направлениями вращения
    double Mz = 0;
    for (const auto& r : t.rotors) Mz += r.hubLoads.moment.z;
    T::near("ΣMz реакции роторов, Н·м", Mz, 0, 0.02);
    // теория импульса: P_ид = T^1.5/√(2ρA) на ротор, FM малого винта 0.5…0.8
    const double A = vtol::kPi * 0.127 * 0.127, rho = t.condition.atm.rho;
    const double Pid = 4 * std::pow(W / 4, 1.5) / std::sqrt(2 * rho * A);
    std::printf("   мощность на валу %.1f Вт, идеальная %.1f Вт, FM %.3f\n", Pshaft, Pid, Pid / Pshaft);
    T::within("FM = P_ид/P_вал (винт 10″, данные UIUC 0.5–0.7)", Pid / Pshaft, 0.45, 0.8);
    // запас тяги
    PointResult h = run("bemt", ac, hover(ac, 0), {});
    const double tw = scalar(h, "hover_T_over_W_max");
    // порядок величины: APC 10×4.7 (UIUC) CT 0.10–0.11 → T/W ≈ 8; лопасть, построенная по шагу, даёт CT ниже
    // (реальная геометрия неизвестна, см. README «Ограничения»)
    T::within("T/W на максимальных оборотах (920 kV × 16.8 В × 0.9)", tw, 4, 9);
    T::truth("при T/W > 1.3 замечания нет", !hasFinding(h, "hover_thrust_margin_low"));
    Aircraft weak = quad(true, 400);
    PointResult hw = run("bemt", weak, hover(weak, 0), {});
    // T ∝ ω²·CT(Re): при вдвое меньших оборотах Re вдвое ниже и CT падает (UIUC: на 5–10 %)
    const double r2 = scalar(hw, "hover_T_over_W_max") / (tw * std::pow(400.0 / 920, 2));
    T::within("T/W ∝ ω²·CT(Re): отношение к ω²-оценке (kV 400 против 920)", r2, 0.80, 1.0);
    T::truth("слабые моторы: замечание hover_thrust_margin_low", hasFinding(hw, "hover_thrust_margin_low"));
    // все винты в одну сторону: момент рыскания не уравновесить оборотами без потери симметрии тяги
    Aircraft bad = quad(false, 920);
    PointResult tb = run("trim", bad, hover(bad, 0), {{"full6", "1"}});
    T::truth("все винты в одну сторону: балансировка невыполнима", scalar(tb, "trim_feasible") == 0);
    T::truth("все винты в одну сторону: замечание trim_infeasible", hasFinding(tb, "trim_infeasible"));
}

void testTiltTriHover() {
    VT_SECTION("tilt-tri ред. 7.4: висение против листа 17");
    Aircraft ac = T::aircraftFromJson(T::loadJson(T::dataDir() + "/vtol_tilt_tri_rev7.4.vtol.json"));
    FlightCondition fc = hover(ac, 90);
    PointResult t = run("trim", ac, fc, {});
    T::truth("висение: балансировка сошлась", scalar(t, "trim_converged") == 1);
    const double kgf = 9.80665;
    std::map<std::string, double> thr;
    for (const auto& r : t.rotors) thr[r.rotorId] = r.thrust / kgf;
    // лист 17: 5.58 кгс на передний, 5.47 на задний; ЦТ из масс (0.7945) — распределение по рычагам
    T::rel("тяга переднего правого, кгс (лист 17: 5.58)", thr["front_r"], 5.58, 0.10);
    T::rel("тяга переднего левого, кгс (лист 17: 5.58)", thr["front_l"], 5.58, 0.10);
    T::rel("тяга заднего, кгс (лист 17: 5.47)", thr["rear"], 5.47, 0.10);
    T::rel("сумма тяг = вес 16.68 кгс", thr["front_r"] + thr["front_l"] + thr["rear"], 16.68, 0.02);
    T::rel("электрическая мощность, Вт (лист 17: 2600)", scalar(t, "power_electric_W"), 2600, 0.10);
    // поверхности при V = 0: только то, что в струях; полосы вне струи без нагрузки, Cl конечны
    double clAbsMax = 0;
    for (const auto& L : t.spanLoads)
        for (double c : L.cl) clAbsMax = std::max(clAbsMax, std::abs(c));
    T::within("висение: |Cl| полос (вне струи 0, за срывом по поляре)", clAbsMax, 0, 2.0);
    auto vt = t.byComponent.find("vtail");
    if (vt != t.byComponent.end()) {
        std::printf("   V-оперение в струе: F = (%.2f, %.2f, %.2f) Н\n", vt->second.force.x, vt->second.force.y, vt->second.force.z);
        T::truth("висение: сила на V-оперении в струе направлена вниз (download)", vt->second.force.z < 0);
        T::within("висение: download V-оперения < 2 % веса", -vt->second.force.z / (16.68 * kgf), 0, 0.02);
    }
    T::truth("висение: статус Ok (решение за срывом сошлось по мягкому критерию)", t.status == Status::Ok);
    {
        // глубокий срыв в струе (V-оперение под заднем винтом, α ≈ −90°) решается точно (нагрузка по поляре от
        // геометрического угла): несошедшихся полос нет (раньше невязка 0.02…0.15 ходила по циклу)
        bool warn = false;
        for (const auto& m : t.messages)
            warn = warn || (m.level == Message::Level::Warning && m.text.find("полос не сошлись") != std::string::npos);
        std::printf("   висение: несошедшихся полос VLM %g\n", scalar(t, "vlm_unconverged_strips"));
        T::truth("висение: несошедшихся полос нет (скаляр 0, без Warning)", scalar(t, "vlm_unconverged_strips") == 0 && !warn);
    }
    {
        // гладкость: мощность балансировки по массе (−0.4…+0.4 кг) — квадратичная кривая без шума
        // (до точного решения глубокого срыва: σ 2.2 Вт, макс. 5 Вт из-за остановки итераций VLM на разных шагах)
        Aircraft a0 = ac;
        for (auto& m : a0.motors) { m.r0 = 0.0482; m.i0 = 2.6; m.maxCurrent = 81; }
        const physics::EvalOptions eo = physics::evalOptionsFrom({}, "trim");
        std::vector<double> xs, ps;
        for (int k = 0; k <= 8; ++k) {
            const double dm = -0.4 + 0.1 * k;
            Aircraft a = a0;
            MassItem mi;
            mi.name = "доп";
            mi.mass = 0.4 + dm;
            mi.count = 1;
            mi.position = {0.7945, 0, 0.1};
            a.masses.push_back(mi);
            const physics::TrimResult tr = physics::trimAircraft(a, fc, eo, physics::TrimOptions{});
            xs.push_back(dm);
            ps.push_back(tr.eval.electricPower);
        }
        double S[5] = {0, 0, 0, 0, 0}, B[3] = {0, 0, 0};
        for (std::size_t i = 0; i < xs.size(); ++i) {
            double p = 1;
            for (int j = 0; j < 5; ++j) { S[j] += p; if (j < 3) B[j] += p * ps[i]; p *= xs[i]; }
        }
        double A[3][4] = {{S[0], S[1], S[2], B[0]}, {S[1], S[2], S[3], B[1]}, {S[2], S[3], S[4], B[2]}};
        for (int k = 0; k < 3; ++k)
            for (int i = k + 1; i < 3; ++i) {
                const double f = A[i][k] / A[k][k];
                for (int j = k; j < 4; ++j) A[i][j] -= f * A[k][j];
            }
        double c[3];
        for (int k = 2; k >= 0; --k) {
            double sm = A[k][3];
            for (int j = k + 1; j < 3; ++j) sm -= A[k][j] * c[j];
            c[k] = sm / A[k][k];
        }
        double mx = 0;
        for (std::size_t i = 0; i < xs.size(); ++i) mx = std::max(mx, std::abs(ps[i] - (c[0] + c[1] * xs[i] + c[2] * xs[i] * xs[i])));
        std::printf("   висение: P(масса) %.1f…%.1f Вт, dP/dm %.1f Вт/кг\n", ps.front(), ps.back(), c[1]);
        T::near("висение: отклонение P балансировки от квадратичной кривой по массе, макс., Вт", mx, 0, 0.05);
    }
    // привод по модели electric: паспорт V6215-210KV (R0 0.0482 Ом, I0 2.6 А — по треду справки, PR 15)
    Aircraft ae = ac;
    for (auto& m : ae.motors) { m.r0 = 0.0482; m.i0 = 2.6; m.maxCurrent = 81; }
    PointResult te = run("trim", ae, fc, {});
    const double Pe = scalar(te, "power_electric_W");
    double Pshaft = 0;
    for (const auto& r : te.rotors) Pshaft += r.power;
    std::printf("   модель electric: P_вал %.0f Вт, P_эл %.0f Вт, η привода %.3f, U_б %.1f В, I_б %.1f А\n", Pshaft, Pe,
                Pshaft / Pe, scalar(te, "battery_voltage_V"), scalar(te, "battery_current_A"));
    T::truth("модель electric: ток мотора в результатах", !std::isnan(scalar(te, "rotor_front_r_current_A")));
    T::within("модель electric: η привода (мотор × ESC 0.95)", Pshaft / Pe, 0.70, 0.95);
    T::rel("модель electric: мощность висения, Вт (лист 17: 2600)", Pe, 2600, 0.15);
    T::rel("модель electric: ток батареи = P_эл / U_б", scalar(te, "battery_current_A"), Pe / scalar(te, "battery_voltage_V"), 0.02);
}


// Лишние неизвестные балансировки (3 ротора на 3 продольных уравнения): распределение по минимуму P_эл
// при тяге ≥ 0. Независимая проверка оптимальности: балансировка с обоими задними оборотами, заданными на
// ±3 % от найденных (одна степень свободы снята), не дешевле найденной. Шум мощности ~ 0.5–1 Вт.
// До 2026-12-16 (шаг минимальной нормы) решение зависело от начального α: на 20 м/с при α0 = 8°
// передние винты −8.5 Н, задний 26.6 Н, P 1107 Вт против 846 Вт при α0 = 0.
void testTrimAllocation() {
    VT_SECTION("tilt-tri ред. 7.4: балансировка с лишними роторами — минимум мощности");
    Aircraft ac = T::aircraftFromJson(T::loadJson(T::dataDir() + "/vtol_tilt_tri_rev7.4.vtol.json"));
    for (auto& m : ac.motors) { m.r0 = 0.0482; m.i0 = 2.6; m.maxCurrent = 81; }
    std::map<std::string, std::string> oo{{"nSpanWing", "16"}, {"nSpanOther", "8"}, {"nChord", "4"}, {"nPsi", "12"}, {"fields", "0"}};
    physics::EvalOptions eo = physics::evalOptionsFrom(oo, "trim");
    eo.rotors = true;
    for (double V : {16.0, 20.0}) {
        auto trimAt = [&](double a0, double rearRpm, physics::TrimOptions::Allocation al) {
            FlightCondition fc;
            fc.airspeed = V;
            fc.alphaDeg = a0;
            for (const auto& r : ac.rotors) fc.rotors[r.id].tiltDeg = 0;
            if (rearRpm > 0) fc.rotors["rear"].rpm = rearRpm;
            physics::TrimOptions to;
            to.allocation = al;
            return physics::trimAircraft(ac, fc, eo, to);
        };
        const auto MP = physics::TrimOptions::Allocation::MinPower, MN = physics::TrimOptions::Allocation::MinNorm;
        const physics::TrimResult t0 = trimAt(0, 0, MP), t8 = trimAt(8, 0, MP), n0 = trimAt(0, 0, MN);
        const double P0 = t0.eval.electricPower, P8 = t8.eval.electricPower;
        char nm[120];
        std::snprintf(nm, sizeof nm, "V %.0f: балансировка найдена (α0 0 и 8°)", V);
        T::truth(nm, t0.converged && t8.converged);
        double tmin = 1e9;
        for (const auto* t : {&t0, &t8})
            for (const auto& re : t->eval.rotors) if (re.active) tmin = std::min(tmin, re.result.thrust);
        std::snprintf(nm, sizeof nm, "V %.0f: тяга каждого работающего винта ≥ 0, Н", V);
        T::within(nm, tmin, -0.05, 1e9);
        std::snprintf(nm, sizeof nm, "V %.0f: P_эл не зависит от начального α (8° против 0°), Вт", V);
        T::near(nm, P8, P0, 2.0);
        std::snprintf(nm, sizeof nm, "V %.0f: P_эл ≤ решения минимальной нормы + 0.5 Вт", V);
        T::truth(nm, P0 <= n0.eval.electricPower + 0.5);
        const double rpm = t0.rpm.at("rear");
        for (double k : {0.97, 1.03}) {
            const physics::TrimResult tk = trimAt(0, rpm * k, MP);
            std::snprintf(nm, sizeof nm, "V %.0f: задний винт ×%.2f оборотов — не дешевле минимума (−1 Вт шум)", V, k);
            T::truth(nm, tk.converged && tk.eval.electricPower >= P0 - 1.0);
            std::printf("   V %.0f: P* %.2f Вт (α0 8°: %.2f), задний ×%.2f: %.2f Вт, мин. нормы %.2f Вт\n", V, P0, P8, k,
                        tk.eval.electricPower, n0.eval.electricPower);
        }
    }
    {
        // allocTolRel 1e-4: мощность балансировки по массе гладкая. По умолчанию (1e-3) σ 0.06…0.2 Вт: спуск
        // останавливается на разных шагах, и шум по допуску немонотонен (3e-4 на этой сетке тоже 0.08 Вт)
        std::vector<double> xs, ps;
        for (int k = 0; k < 5; ++k) {
            const double dm = -0.4 + 0.8 * k / 4;
            Aircraft a = ac;
            MassItem mi;
            mi.name = "доп";
            mi.mass = 0.4 + dm;
            mi.position = {0.7945, 0, 0.1};
            a.masses.push_back(mi);
            FlightCondition fc;
            fc.airspeed = 20;
            physics::TrimOptions to;
            to.allocTolRel = 1e-4;
            xs.push_back(dm);
            ps.push_back(physics::trimAircraft(a, fc, eo, to).eval.electricPower);
        }
        double S[5] = {0, 0, 0, 0, 0}, B[3] = {0, 0, 0};
        for (std::size_t i2 = 0; i2 < xs.size(); ++i2) {
            double p = 1;
            for (int j2 = 0; j2 < 5; ++j2) { S[j2] += p; if (j2 < 3) B[j2] += p * ps[i2]; p *= xs[i2]; }
        }
        double A[3][4] = {{S[0], S[1], S[2], B[0]}, {S[1], S[2], S[3], B[1]}, {S[2], S[3], S[4], B[2]}};
        for (int k = 0; k < 3; ++k)
            for (int i2 = k + 1; i2 < 3; ++i2) {
                const double f = A[i2][k] / A[k][k];
                for (int j2 = k; j2 < 4; ++j2) A[i2][j2] -= f * A[k][j2];
            }
        double c[3];
        for (int k = 2; k >= 0; --k) {
            double sm = A[k][3];
            for (int j2 = k + 1; j2 < 3; ++j2) sm -= A[k][j2] * c[j2];
            c[k] = sm / A[k][k];
        }
        double mx = 0;
        for (std::size_t i2 = 0; i2 < xs.size(); ++i2) mx = std::max(mx, std::abs(ps[i2] - (c[0] + c[1] * xs[i2] + c[2] * xs[i2] * xs[i2])));
        std::printf("   20 м/с, allocTolRel 1e-4: P(масса) %.1f…%.1f Вт, dP/dm %.1f Вт/кг\n", ps.front(), ps.back(), c[1]);
        T::near("20 м/с, allocTolRel 1e-4: отклонение P от квадратичной кривой по массе, макс., Вт", mx, 0, 0.02);
    }
}

void testTiltTriCruiseRotorSet() {
    VT_SECTION("tilt-tri ред. 7.4: крейсер 20 м/с, набор работающих роторов (rotorSet)");
    Aircraft ac = T::aircraftFromJson(T::loadJson(T::dataDir() + "/vtol_tilt_tri_rev7.4.vtol.json"));
    for (auto& m : ac.motors) { m.r0 = 0.0482; m.i0 = 2.6; m.maxCurrent = 81; }  // паспорт V6215 (PR 20)
    FlightCondition fc;
    fc.label = "крейсер 20";
    fc.airspeed = 20;
    for (const auto& r : ac.rotors) fc.rotors[r.id].tiltDeg = 0;
    PointResult all = run("trim", ac, fc, {{"rotorSet", "all"}});
    PointResult rear = run("trim", ac, fc, {{"rotorSet", "rear"}});
    PointResult au = run("trim", ac, fc, {{"rotorSet", "auto"}});
    PointResult def = run("trim", ac, fc, {});
    const double pAll = scalar(all, "power_electric_W"), pRear = scalar(rear, "power_electric_W"), pAuto = scalar(au, "power_electric_W");
    std::printf("   мощность: все роторы %.0f Вт, только задний (передние остановлены, Cd 1) %.0f Вт, auto %.0f Вт (наборов %g)\n",
                pAll, pRear, pAuto, scalar(au, "trim_rotor_sets_tried"));
    T::near("по умолчанию rotorSet = all (решение о схеме — пользователя)", scalar(def, "power_electric_W"), pAll, 1e-6);
    T::near("по умолчанию: один набор", scalar(def, "trim_rotor_sets_tried"), 1, 0);
    T::truth("все роторы: балансировка выполнима", scalar(all, "trim_feasible") == 1);
    T::truth("только задний: балансировка выполнима", scalar(rear, "trim_feasible") == 1);
    T::truth("только задний: передние выключены в результате",
             scalar(rear, "trim_rotor_on_front_r") == 0 && scalar(rear, "trim_rotor_on_front_l") == 0 &&
                 scalar(rear, "trim_rotor_on_rear") == 1);
    // сопротивление остановленного винта: q·S_лоп·Cd (поток вдоль оси, Cd 1), S_лоп = B·∫c dr по лопасти расчёта
    {
        const Rotor* fr = nullptr;
        for (const auto& r : ac.rotors) if (r.id == "front_r") fr = &r;
        const physics::BladeGeom bg = physics::makeBlade(*fr, 400);
        double S = 0, Sax = 0;
        for (std::size_t k = 0; k + 1 < bg.r.size(); ++k) {
            const double dS = 0.5 * (bg.chord[k] + bg.chord[k + 1]) * (bg.r[k + 1] - bg.r[k]);
            S += dS;
            Sax += dS * std::pow(std::cos(0.5 * (bg.beta[k] + bg.beta[k + 1])), 2);
        }
        S = (S + bg.chord.front() * (bg.r.front() - bg.Rhub) + bg.chord.back() * (bg.R - bg.r.back())) * bg.B;
        Sax *= bg.B * S / (S - (bg.chord.front() * (bg.r.front() - bg.Rhub) + bg.chord.back() * (bg.R - bg.r.back())) * bg.B);
        const double qd = 0.5 * rear.condition.atm.rho * 400;
        const double al = vtol::kPi / 180 * scalar(rear, "trim_alpha_deg");
        // ось винта при наклоне 0 — вдоль x; поток под углом α к оси: |cos θ| = cos α
        const double Dref = qd * (1.0 * Sax * std::cos(al) + 0.05 * S * (1 - std::cos(al)));
        // T_c = D/(ρV²D²) для сравнения с NACA TR-464 (зафиксированный винт: 0,0227 при β 22°, больше при меньшем β)
        const double Tc = scalar(rear, "rotor_front_r_stopped_drag_N") / (rear.condition.atm.rho * 400 * fr->diameter * fr->diameter);
        std::printf("   T_c остановленного 22″ (β₀.₇₅ ≈ 9°) = %.4f; NACA TR-464: 0,0227 при β 22°\n", Tc);
        T::within("остановленный винт: T_c порядка NACA TR-464 (0,0227 при 22°; при β 9° больше)", Tc, 0.015, 0.045);
        std::printf("   остановленный 22″: S лопастей %.4f м², D %.2f Н (ручной %.2f Н)\n", S,
                    scalar(rear, "rotor_front_r_stopped_drag_N"), Dref);
        T::rel("остановленный винт: D = q·S_лоп·Cd (ручной расчёт)", scalar(rear, "rotor_front_r_stopped_drag_N"), Dref, 0.01);
        T::truth("остановленный винт: сила в разбивке по компонентам", rear.byComponent.count("rotor_stopped:front_r") == 1);
    }
    T::truth("auto: выполнима", scalar(au, "trim_feasible") == 1);
    T::near("auto выбирает наименьшую мощность (не больше, чем только задний)", std::min(pAuto - pRear, 0.0), 0, 1.0);
    T::truth("auto: не больше, чем все роторы", pAuto <= pAll + 1.0);
    T::truth("auto: передние пары включаются/выключаются вместе",
             scalar(au, "trim_rotor_on_front_r") == scalar(au, "trim_rotor_on_front_l"));
    T::near("auto: просчитано 2² − 1 = 3 набора (пара + задний)", scalar(au, "trim_rotor_sets_tried"), 3, 0);
    T::truth("замечание cruise_rotor_set_suboptimal, если все роторы дороже > 15 %",
             (pAll > 1.15 * pAuto) == hasFinding(au, "cruise_rotor_set_suboptimal"));
    // без сопротивления остановленных (Cd 0) выгода больше — модель сопротивления влияет на выбор
    PointResult rear0 = run("trim", ac, fc, {{"rotorSet", "rear"}, {"stoppedRotorCd", "0"}});
    T::truth("Cd остановленного 0 → мощность меньше, чем при Cd 1", scalar(rear0, "power_electric_W") < pRear);
    // при V < 5 м/с auto = all (висение)
    PointResult h = run("trim", ac, hover(ac, 90), {{"rotorSet", "auto"}});
    T::near("висение: auto не перебирает наборы", scalar(h, "trim_rotor_sets_tried"), 1, 0);
}
}  // namespace

int main() {
    try {
        testRegistry();
        testConventional();
        testQuad();
        testTiltTriCruiseRotorSet();
        testTrimAllocation();
        testTiltTriHover();
    } catch (const std::exception& e) {
        std::printf("FAIL | исключение: %s\n", e.what());
        return 1;
    }
    return T::finish("test_solvers");
}
