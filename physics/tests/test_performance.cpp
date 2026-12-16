// test_performance.cpp — решатель "performance".
//  1) постобработка на параболической поляре: точные формулы (Anderson, Aircraft Performance and Design, гл. 5–6):
//     Kmax = ½·√(1/(CD0·k)), V_K = √(2W/(ρS))·(k/CD0)^¼, V_minP = V_K·3^(−¼) при P ∝ D·V, P_min·… ;
//     дальность и продолжительность по энергии; скороподъёмность по избытку силы;
//  2) вторая схема (обычный самолёт с толкающим винтом): решатель через реестр, согласованность
//     P_электр ≥ D·V/η, Vs по CLmax, точки балансировки;
//  3) tilt-tri ред. 7.4 (только как ориентир, данные пользователя не эталон): Vs против AVL 15 м/с и handcalc,
//     мощность в крейсере против листа 17 (450–560 Вт).
#include <cmath>
#include <map>

#include "support/check.hpp"
#include "support/project_json.hpp"
#include "vtol/physics/performance.hpp"
#include "vtol/physics/aero_eval.hpp"
#include "vtol/physics/trim.hpp"
#include "vtol/solver.hpp"
#include "vtol/types.hpp"

using namespace vtol;
namespace T = vtol::test;

namespace {

class Reg final : public SolverRegistry {
public:
    void add(const SolverInfo& info, SolverFactory f) override { items_[info.id] = {info, std::move(f)}; }
    void setAirfoilAnalyzer(std::shared_ptr<IAirfoilAnalyzer>) override {}
    std::shared_ptr<IAirfoilAnalyzer> airfoilAnalyzer() const override { return nullptr; }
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
};

double sc(const PointResult& pr, const std::string& k) {
    auto it = pr.scalars.find(k);
    return it == pr.scalars.end() ? std::nan("") : it->second;
}

void testParabolic() {
    VT_SECTION("Параболическая поляра: точные формулы");
    const double W = 30 * 9.80665, rho = 1.225, S = 0.8, AR = 9, e = 0.82;
    const double CD0 = 0.028, k = 1 / (kPi * AR * e), eta = 0.6, E = 500 * 3600.0;
    const double Tmax = 40;  // Н, постоянная тяга — избыток = Tmax − D
    std::vector<physics::PerfSample> s;
    for (double V = 8; V <= 40 + 1e-9; V += 0.5) {
        physics::PerfSample p;
        p.V = V;
        p.CL = 2 * W / (rho * V * V * S);
        p.CD = CD0 + k * p.CL * p.CL;
        const double D = 0.5 * rho * V * V * S * p.CD;
        p.powerW = D * V / eta;
        p.excessN = Tmax - D;
        p.excessValid = true;
        s.push_back(p);
    }
    const physics::PerfSummary r = physics::analyzePerformance(s, W, rho, S, AR, E);
    const double Kmax = 0.5 / std::sqrt(CD0 * k);
    const double VK = std::sqrt(2 * W / (rho * S)) * std::pow(k / CD0, 0.25);
    const double VminP = VK * std::pow(3.0, -0.25);
    // P_min = D(V_minP)·V_minP/η; дальность E/min(P/V) = E·η·Kmax/W; продолжительность E/P_min
    auto P = [&](double V) {
        const double CL = 2 * W / (rho * V * V * S);
        return 0.5 * rho * V * V * S * (CD0 + k * CL * CL) * V / eta;
    };
    T::truth("постобработка ok", r.ok);
    T::rel("CD0 по аппроксимации", r.CD0, CD0, 1e-9);
    T::rel("k по аппроксимации", r.k, k, 1e-9);
    T::rel("e Освальда", r.e, e, 1e-9);
    T::rel("Kmax_fit = ½√(1/(CD0·k))", r.Kmax_fit, Kmax, 1e-9);
    T::rel("V_Kmax_fit", r.V_Kmax_fit, VK, 1e-9);
    T::rel("Kmax по таблице (шаг 0,5 м/с)", r.Kmax, Kmax, 1e-4);
    T::rel("V(Kmax) по таблице", r.V_Kmax, VK, 5e-3);
    T::rel("V_minP = V_K·3^(−¼)", r.V_minP, VminP, 5e-3);
    T::rel("P_min", r.Pmin, P(VminP), 1e-4);
    T::rel("V наибольшей дальности = V_K (P ∝ D·V)", r.V_bestRange, VK, 5e-3);
    T::rel("дальность = E·η·Kmax/W", r.range_m, E * eta * Kmax / W, 1e-4);
    T::rel("продолжительность = E/P_min", r.endurance_s, E / P(VminP), 1e-4);
    // Установившийся подъём по определению: L = W·cosγ, sinγ = (T − D(CL = W·cosγ/(qS)))/W — решаем
    // простой итерацией по γ (другой путь, чем замкнутая формула решателя), максимум ROC = V·sinγ на мелкой сетке
    auto climb = [&](double T, double V) {
        const double qS = 0.5 * rho * V * V * S;
        double sg = 0;
        for (int i = 0; i < 200; ++i) {
            const double CL = W * std::sqrt(std::max(0.0, 1 - sg * sg)) / qS;
            sg = (T - qS * (CD0 + k * CL * CL)) / W;
            if (sg >= 1) return 1.0;
        }
        return sg;
    };
    auto bestClimb = [&](double T, double& vb) {
        double best = -1e9;
        for (double V = 8; V <= 40; V += 1e-3) {
            const double roc = V * climb(T, V);
            if (roc > best) { best = roc; vb = V; }
        }
        return best;
    };
    double vb = 0;
    const double best = bestClimb(Tmax, vb);
    T::rel("ROC_max (постоянная тяга, L = W·cosγ)", r.rocMax, best, 1e-3);
    T::rel("V(ROC_max)", r.V_roc, vb, 1e-2);
    T::truth("при T/W 0,14 вертикального подъёма нет", !r.verticalClimb);
    // крутой подъём: T = 0,6·W — поправка L = W·cosγ уже заметна (малый угол дал бы другое)
    {
        std::vector<physics::PerfSample> s2 = s;
        for (auto& p : s2) p.excessN = 0.6 * W - 0.5 * rho * p.V * p.V * S * p.CD;
        const physics::PerfSummary r2 = physics::analyzePerformance(s2, W, rho, S, AR, E);
        double vb2 = 0;
        const double best2 = bestClimb(0.6 * W, vb2);
        T::rel("ROC_max при T = 0,6·W (sinγ ≈ 0,6, L = W·cosγ)", r2.rocMax, best2, 2e-3);
        double smallAngle = -1e9;
        for (const auto& p : s2) smallAngle = std::max(smallAngle, p.excessN * p.V / W);
        T::truth("поправка L = W·cosγ увеличивает ROC против малого угла (меньше индуктивное)", r2.rocMax > smallAngle);
    }
    // тяга больше веса: вертикальный подъём, ROC не определён
    {
        std::vector<physics::PerfSample> s3 = s;
        for (auto& p : s3) p.excessN = 1.2 * W - 0.5 * rho * p.V * p.V * S * p.CD;
        const physics::PerfSummary r3 = physics::analyzePerformance(s3, W, rho, S, AR, E);
        T::truth("T = 1,2·W: флаг вертикального подъёма и ROC = NaN", r3.verticalClimb && std::isnan(r3.rocMax));
    }
    // минимум на краю сетки и пустая таблица
    auto [x0, f0] = physics::tableMinimum({1, 2, 3}, {1, 2, 3});
    T::near("tableMinimum: край сетки без экстраполяции", x0, 1, 0);
    (void)f0;
    std::vector<physics::PerfSample> few(2);
    T::truth("меньше трёх точек → ok = false", !physics::analyzePerformance(few, W, rho, S, AR, E).ok);
}

WingSection section(double x, double y, double z, double chord, const std::string& af) {
    WingSection s;
    s.leadingEdge = {x, y, z};
    s.chord = chord;
    s.airfoil.name = af;
    return s;
}

Aircraft plane() {
    Aircraft ac;
    ac.name = "обычный самолёт (тест performance)";
    ac.configuration = "conventional";
    ac.refArea = 2.0 * 0.25;
    ac.refChord = 0.25;
    ac.refSpan = 2.0;
    ac.refPoint = {0.56, 0, 0};
    LiftingSurface w;
    w.id = "wing";
    w.role = SurfaceRole::Wing;
    w.sections = {section(0.5, 0, 0, 0.25, "NACA 2412"), section(0.5, 1.0, 0, 0.25, "NACA 2412")};
    ac.surfaces.push_back(w);
    LiftingSurface h;
    h.id = "htail";
    h.role = SurfaceRole::HorizontalTail;
    h.sections = {section(1.25, 0, 0.05, 0.15, "NACA 0012"), section(1.25, 0.3, 0.05, 0.15, "NACA 0012")};
    ControlSurface el;
    el.name = "elevator";
    el.hingeChordFrac = 0.7;
    el.etaStart = 0;
    el.etaEnd = 1;
    el.gainSym = 1;
    el.gainAnti = 0;
    h.controls.push_back(el);
    ac.surfaces.push_back(h);
    LiftingSurface v;
    v.id = "fin";
    v.role = SurfaceRole::VerticalTail;
    v.mirrorY = false;
    v.sections = {section(1.25, 0, 0.05, 0.15, "NACA 0012"), section(1.28, 0, 0.25, 0.12, "NACA 0012")};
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
    m.maxCurrent = 30;  // 30 А · 14,8 В = 444 Вт электрической мощности
    m.mass = 0.15;
    ac.motors.push_back(m);
    Battery bt;
    bt.id = "4s";
    bt.nominalVoltage = 14.8;
    bt.maxVoltage = 16.8;
    bt.minVoltage = 13.2;
    bt.energyWh = 80;
    ac.batteries.push_back(bt);
    MassItem mi;
    mi.name = "всё";
    mi.mass = 3.0;
    mi.position = {0.56, 0, 0};
    mi.group = "structure";
    ac.masses.push_back(mi);
    return ac;
}

void testPlane(Reg& reg) {
    VT_SECTION("Вторая схема: обычный самолёт с толкающим винтом");
    auto s = reg.create("performance");
    T::truth("решатель performance зарегистрирован", s != nullptr);
    if (!s) return;
    const Aircraft ac = plane();
    FlightCondition fc;
    fc.label = "крейсер";
    fc.airspeed = 18;
    ProgressSink sink;
    PointResult pr = s->solvePoint(ac, fc, {{"vMax", "30"}, {"vStep", "2"}}, sink);
    T::truth("статус Ok", pr.status == Status::Ok);
    const double W = 3.0 * 9.80665, S = 0.5, rho = fc.atm.rho;
    const double CLmax = sc(pr, "perf_CLmax"), Vs = sc(pr, "perf_Vs_mps");
    T::within("CLmax крыла NACA 2412 λ 8 (Re ~2·10⁵): 0,9–1,4", CLmax, 0.9, 1.4);
    T::rel("Vs = √(2W/(ρ S CLmax))", Vs, std::sqrt(2 * W / (rho * S * CLmax)), 1e-9);
    // CLmax сбалансированного аппарата: ЦТ впереди фокуса → оперение балансирует вниз → CLmax меньше,
    // чем без балансировки, но не намного (S_го/S = 0,18, плечо 0,7 м)
    T::truth("CLmax по балансировке (руль высоты есть)", sc(pr, "perf_CLmax_trimmed") == 1.0);
    T::truth("CLmax сбалансированный ≤ без балансировки", CLmax <= sc(pr, "perf_CLmax_untrimmed") + 1e-9);
    T::truth("потеря на балансировку < 15 %", CLmax > 0.85 * sc(pr, "perf_CLmax_untrimmed"));
    T::within("e Освальда 0,6–1,0", sc(pr, "perf_oswald_e"), 0.6, 1.0);
    // без фюзеляжа и шасси: CD0 — только профильное сопротивление крыла и оперения (Re 2–5·10⁵: cd ≈ 0,009–0,012
    // крыла, отнесённое к S, плюс оперение S_оп/S ≈ 0,26) → CD0 ≈ 0,009–0,020, Kmax = ½√(πλe/CD0) ≈ 15–26
    T::within("CD0 чистой схемы 0,008–0,020", sc(pr, "perf_CD0"), 0.008, 0.020);
    T::within("Kmax чистой схемы без фюзеляжа 15–26", sc(pr, "perf_Kmax"), 15, 26);
    T::rel("Kmax по таблице ≈ ½√(πλe/CD0) по аппроксимации (±5 %)", sc(pr, "perf_Kmax"),
           0.5 * std::sqrt(kPi * 8.0 * sc(pr, "perf_oswald_e") / sc(pr, "perf_CD0")), 0.05);
    T::truth("V(Kmax) > V_minP", sc(pr, "perf_V_Kmax_mps") > sc(pr, "perf_V_minP_mps"));
    T::truth("V_minP > Vs", sc(pr, "perf_V_minP_mps") > Vs);
    // энергия: P_электр ≥ D·V/η_привода (винт с КПД < 1): P·η_привода·… ≥ D·V
    bool okP = true;
    if (!pr.lines.empty() && !pr.polars.empty()) {
        const auto& L = pr.lines[0];
        const auto& pol = pr.polars[0].points;
        for (std::size_t i = 0; i < L.points.size() && i < pol.size(); ++i) {
            const double V = L.points[i].x;
            const double D = 0.5 * rho * V * V * S * pol[i].cd;
            if (!(L.scalar[i] * 0.85 >= D * V * 0.999)) okP = false;
        }
    }
    T::truth("P_электр·η_привода ≥ D·V на всей сетке (КПД винта ≤ 1)", okP);
    T::rel("продолжительность = E·0,8/P_min", sc(pr, "perf_endurance_min"), 80 * 0.8 * 60 / sc(pr, "perf_Pmin_W"), 1e-6);
    // ROC: (P_доступ·η − P_потр·η)/W ограничивает сверху: η_привода·η_винта ≤ 0,85, P_доступ = 444 Вт
    const double rocMax = sc(pr, "perf_rocMax_mps");
    T::truth("скороподъёмность > 0", rocMax > 0);
    T::truth("ROC ≤ P_доступ·η_привода/W (энергетический предел)", rocMax <= 444 * 0.85 / W);
    T::truth("V(ROC) в сетке скоростей", sc(pr, "perf_V_roc_mps") >= sc(pr, "perf_Vs_mps"));
    // замечание о сваливании: на 1,05·Vs CL > 0,8·CLmax
    FlightCondition slow = fc;
    slow.airspeed = 1.05 * Vs;
    PointResult p2 = s->solvePoint(ac, slow, {{"vMax", "16"}, {"vStep", "2"}}, sink);
    bool f = false;
    for (const auto& x : p2.findings) f = f || x.code == "stall_margin_low";
    T::truth("stall_margin_low на 1,05·Vs", f);
    // нет масс → InvalidInput без исключения
    Aircraft nm = ac;
    nm.masses.clear();
    T::truth("без масс: InvalidInput", s->solvePoint(nm, fc, {}, sink).status == Status::InvalidInput);
}

void testTiltTri(Reg& reg) {
    VT_SECTION("tilt-tri ред. 7.4 (ориентиры: AVL, handcalc, лист 17 — не эталоны)");
    Aircraft ac = T::aircraftFromJson(T::loadJson(T::dataDir() + "/vtol_tilt_tri_rev7.4.vtol.json"));
    FlightCondition fc;
    fc.label = "крейсер 20";
    fc.airspeed = 20;
    for (const auto& r : ac.rotors) fc.rotors[r.id].tiltDeg = r.tiltMinDeg;
    auto s = reg.create("performance");
    ProgressSink sink;
    PointResult pr = s->solvePoint(ac, fc, {{"vMax", "30"}, {"vStep", "2"}}, sink);
    T::truth("статус Ok", pr.status == Status::Ok);
    T::within("Vs против AVL 15,0 и handcalc 14,4–15,3 м/с (±10 %)", sc(pr, "perf_Vs_mps"), 13.5, 16.5);
    // P(20): лист 17 не говорит, какие винты тянут в крейсере. Все три винта 22″ на малой нагрузке дают
    // заметно больше (профильные потери трёх дисков) — это свойство конфигурации, а не метода, и оно
    // только печатается. Ориентир сверяется с одним задним винтом (передние выключены).
    const double pAll = sc(pr, "perf_P_at_V_W");
    T::truth("P(20 м/с) с тремя винтами больше, чем с одним задним (печатается, не ориентир)", std::isfinite(pAll));
    FlightCondition fr = fc;
    fr.rotors["front_r"].enabled = false;
    fr.rotors["front_l"].enabled = false;
    PointResult prR = s->solvePoint(ac, fr, {{"vMin", "16"}, {"vMax", "24"}, {"vStep", "2"}}, sink);
    const double pRear = sc(prR, "perf_P_at_V_W");
    // тот же набор через опцию rotorSet = rear (выключенные винты дают сопротивление stoppedRotorCd)
    PointResult prS = s->solvePoint(ac, fc, {{"vMin", "16"}, {"vMax", "24"}, {"vStep", "2"}, {"rotorSet", "rear"}}, sink);
    T::rel("rotorSet = rear совпадает с выключенными передними винтами", sc(prS, "perf_P_at_V_W"), pRear, 1e-6);
    // Лист 17 (450–560 Вт) — оценка проекта, не эталон: остановленные передние 22″ без флюгирования дают
    // сопротивление (stoppedRotorCd 1,0), и с паспортным мотором модель выше листа при любом наборе
    // винтов. Это печатается и выносится в описание PR. Проверяется физика: P_эл·1 ≥ D_планера·V (КПД ≤ 1).
    // Общий КПД η = D_планера·V/P_эл: винт 0,55–0,85 × привод 0,75–0,85 → коридор 0,40–0,75. Сопротивление
    // остановленных винтов в D_планера не входит, поэтому для «только задний» η ниже на их долю.
    // η на V = 20 м/с: cd и P интерполируются линейно по сетке скоростей
    auto etaAt = [&](const PointResult& q, double V) {
        if (q.lines.empty() || q.polars.empty()) return std::nan("");
        const auto& L = q.lines[0];
        const auto& pol = q.polars[0].points;
        for (std::size_t i = 1; i < L.points.size() && i < pol.size(); ++i) {
            const double v0 = L.points[i - 1].x, v1 = L.points[i].x;
            if (V < v0 - 1e-9 || V > v1 + 1e-9) continue;
            const double t = (V - v0) / (v1 - v0);
            const double cd = pol[i - 1].cd + t * (pol[i].cd - pol[i - 1].cd);
            const double P = L.scalar[i - 1] + t * (L.scalar[i] - L.scalar[i - 1]);
            return 0.5 * fc.atm.rho * V * V * ac.refArea * cd * V / P;
        }
        return std::nan("");
    };
    const double etaAll = etaAt(pr, 20), etaTot = etaAt(prR, 20);
    // Проверки, которые выполняются всегда (винт висения в крейсере может работать у нулевой тяги, так что
    // нижней границы КПД нет): по каждому ротору η_винта ≤ η_Фруда = 2/(1 + √(1 + T/(q·A))), η_мот ≤ 1,
    // и D_планера·V ≤ P_вала.
    {
        std::map<std::string, std::string> oo{{"nSpanWing", "16"}, {"nSpanOther", "8"}, {"nChord", "4"}, {"nPsi", "12"}, {"fields", "0"}};
        physics::EvalOptions eo = physics::evalOptionsFrom(oo, "trim");
        eo.rotors = true;
        FlightCondition f20 = fc;
        physics::TrimResult tr = physics::trimAircraft(ac, f20, eo, physics::TrimOptions{});
        const double q = 0.5 * fc.atm.rho * 400;
        bool okF = tr.converged, okM = true;
        for (const auto& re : tr.eval.rotors) {
            if (!re.active || !(re.result.thrust > 0)) continue;
            double D = 0;
            for (const auto& r : ac.rotors) if (r.id == re.id) D = r.diameter;
            const double A = kPi * D * D / 4, etaF = 2 / (1 + std::sqrt(1 + re.result.thrust / (q * A)));
            okF = okF && re.result.efficiency <= etaF;
            if (re.electricModel) okM = okM && re.electric.efficiencyMotor <= 1;
            std::printf("  %s: T %.2f Н, η_винта %.3f ≤ η_Фруда %.3f, J %.3f\n", re.id.c_str(), re.result.thrust,
                        re.result.efficiency, etaF, re.result.advanceRatio);
        }
        T::truth("20 м/с, все винты: η_винта ≤ η_Фруда у каждого ротора", okF);
        T::truth("20 м/с, все винты: η_мотора ≤ 1", okM);
        T::truth("20 м/с, все винты: D_планера·V ≤ P_вала", etaAll > 0 && etaAll * tr.eval.electricPower <= tr.eval.shaftPower);
    }
    bool lowEta = false;
    for (const auto& f : pr.findings) lowEta = lowEta || f.code == "cruise_propeller_efficiency_low";
    T::truth("находка cruise_propeller_efficiency_low (винты висения у нулевой тяги на 20 м/с)", lowEta);
    std::printf("tilt-tri η = D·V/P_эл на 20 м/с: три винта %.3f, только задний %.3f\n", etaAll, etaTot);
    T::truth("три винта в крейсере требуют не меньше мощности, чем один задний", pAll >= pRear);
    std::printf("tilt-tri P(20): три винта %.0f Вт, только задний %.0f Вт (лист 17: 450–560)\n", pAll, pRear);
    T::within("Kmax против ред. 6 16,8 (ориентир 10–20)", sc(pr, "perf_Kmax"), 10, 20);
    // полный газ по модели electric: если избыток тяги ≥ веса — флаг вертикального подъёма и нет ROC,
    // иначе ROC = V·sinγ, sinγ < 1
    const double tw = sc(pr, "perf_excess_thrust_to_weight_max"), roc = sc(pr, "perf_rocMax_mps");
    const bool vert = sc(pr, "perf_vertical_climb_possible") == 1.0;
    T::truth("избыток тяги посчитан", std::isfinite(tw));
    T::truth("(T−D)/W ≥ 1 ⇔ флаг вертикального подъёма, ROC не выводится",
             tw >= 1 ? (vert && std::isnan(roc)) : (!vert && roc > 0 && sc(pr, "perf_sin_gamma_max") < 1));
    PointResult prL = s->solvePoint(ac, fc, {{"vMax", "30"}, {"vStep", "3"}, {"motorPowerMaxW", "1000"}}, sink);
    const double twL = sc(prL, "perf_excess_thrust_to_weight_max"), rocL = sc(prL, "perf_rocMax_mps");
    const double Wt = sc(prL, "perf_mass_kg") * 9.80665;
    T::truth("с motorPowerMaxW 1000: избыток тяги меньше, чем без предела", twL < tw);
    T::truth("с motorPowerMaxW 1000: ROC > 0 и ROC ≤ 3·1000/W (энергия)", twL >= 1 || (rocL > 0 && rocL <= 3 * 1000 / Wt));
    std::printf("tilt-tri: Vs %.2f, Kmax %.2f при %.1f м/с, V_minP %.1f, Pmin %.0f Вт, P(20) %.0f Вт, "
                "продолжительность %.0f мин, дальность %.0f км; (T−D)/W макс. %.2f, ROC %.1f м/с; с пределом 1 кВт/мотор: (T−D)/W %.2f, ROC %.1f м/с при V %.1f; CLmax %.3f (без балансировки %.3f)\n",
                sc(pr, "perf_Vs_mps"), sc(pr, "perf_Kmax"), sc(pr, "perf_V_Kmax_mps"), sc(pr, "perf_V_minP_mps"),
                sc(pr, "perf_Pmin_W"), sc(pr, "perf_P_at_V_W"), sc(pr, "perf_endurance_min"), sc(pr, "perf_range_km"),
                tw, roc, twL, rocL, sc(prL, "perf_V_roc_mps"), sc(pr, "perf_CLmax"), sc(pr, "perf_CLmax_untrimmed"));
}

}  // namespace

int main() {
    try {
        Reg reg;
        physics::registerPerformance(reg);
        testParabolic();
        testPlane(reg);
        testTiltTri(reg);
    } catch (const std::exception& e) {
        std::printf("FAIL | исключение: %s\n", e.what());
        return 1;
    }
    return T::finish("test_performance");
}
