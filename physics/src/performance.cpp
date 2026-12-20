// Лётные характеристики (решатель "performance"). Описание — в vtol/physics/performance.hpp.
#include "vtol/physics/performance.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <memory>
#include <optional>
#include <sstream>

#include "vtol/mass.hpp"
#include "vtol/physics/aero_eval.hpp"
#include "vtol/physics/trim.hpp"
#include "vtol/physics/util.hpp"

#include "contract_init.hpp"

namespace vtol::physics {

namespace {
constexpr double kG = 9.80665;
const char* kPerfVersion = "0.1.0";
}  // namespace

std::pair<double, double> tableMinimum(const std::vector<double>& x, const std::vector<double>& f) {
    const std::size_t n = std::min(x.size(), f.size());
    if (n == 0) return {std::nan(""), std::nan("")};
    std::size_t i = 0;
    for (std::size_t j = 1; j < n; ++j)
        if (f[j] < f[i]) i = j;
    if (i == 0 || i + 1 >= n) return {x[i], f[i]};  // минимум на краю сетки — без уточнения
    // парабола через три точки (неравномерная сетка)
    const double x0 = x[i - 1], x1 = x[i], x2 = x[i + 1];
    const double f0 = f[i - 1], f1 = f[i], f2 = f[i + 1];
    const double d = (x0 - x1) * (x0 - x2) * (x1 - x2);
    const double a = (x2 * (f1 - f0) + x1 * (f0 - f2) + x0 * (f2 - f1)) / d;
    const double b = (x2 * x2 * (f0 - f1) + x1 * x1 * (f2 - f0) + x0 * x0 * (f1 - f2)) / d;
    const double c = f0 - a * x0 * x0 - b * x0;
    if (!(a > 0)) return {x1, f1};
    const double xs = std::clamp(-b / (2 * a), x0, x2);
    return {xs, a * xs * xs + b * xs + c};
}

PerfSummary analyzePerformance(const std::vector<PerfSample>& s, double W, double rho, double S, double AR,
                               double usableEnergyJ) {
    PerfSummary r;
    std::vector<const PerfSample*> ok;
    for (const auto& p : s)
        if (p.feasible && p.V > 0 && p.CL > 0 && p.CD > 0) ok.push_back(&p);
    std::sort(ok.begin(), ok.end(), [](const PerfSample* a, const PerfSample* b) { return a->V < b->V; });
    if (ok.size() < 3) {
        r.note = "меньше трёх выполнимых точек";
        return r;
    }
    // CD = CD0 + k·CL² методом наименьших квадратов по x = CL²
    double sx = 0, sy = 0, sxx = 0, sxy = 0;
    for (const auto* p : ok) {
        const double x = p->CL * p->CL;
        sx += x; sy += p->CD; sxx += x * x; sxy += x * p->CD;
    }
    const double n = static_cast<double>(ok.size());
    const double den = n * sxx - sx * sx;
    if (std::abs(den) > 1e-300) {
        r.k = (n * sxy - sx * sy) / den;
        r.CD0 = (sy - r.k * sx) / n;
    }
    if (r.k > 0 && r.CD0 > 0) {
        r.Kmax_fit = 0.5 / std::sqrt(r.CD0 * r.k);
        r.V_Kmax_fit = std::sqrt(2 * W / (rho * S)) * std::pow(r.k / r.CD0, 0.25);
        if (AR > 0) r.e = 1 / (kPi * AR * r.k);
    }
    // по таблице: максимум K = CL/CD → минимум −K по V
    std::vector<double> V, mK, P, PoV, roc;
    for (const auto* p : ok) {
        V.push_back(p->V);
        mK.push_back(-p->CL / p->CD);
    }
    auto [vk, km] = tableMinimum(V, mK);
    r.V_Kmax = vk;
    r.Kmax = -km;
    std::vector<double> Vp;
    std::vector<double> Vr;
    // Установившийся подъём: L = W·cosγ, sinγ = (T − D(γ))/W. С параболической полярой (k из аппроксимации)
    // D(γ) = D_гор − W·k·CL_гор·sin²γ, отсюда sinγ = e + k·CL·sin²γ, e = (T − D_гор)/W (T при той же V).
    // e ≥ 1 или нет корня < 1 — возможен вертикальный подъём, ROC в самолётной схеме не определён.
    const double kk = r.k > 0 ? r.k : 0;
    for (const auto* p : ok)
        if (p->powerW > 0) {
            Vp.push_back(p->V);
            P.push_back(p->powerW);
            PoV.push_back(p->powerW / p->V);
            if (p->excessValid) {
                const double e = p->excessN / W, a = kk * p->CL;
                double sg = e;
                bool vertical = e >= 1;
                if (!vertical && a > 1e-12) {
                    const double disc = 1 - 4 * a * e;
                    if (disc < 0) vertical = true;
                    else sg = (1 - std::sqrt(disc)) / (2 * a);
                }
                if (sg >= 1) vertical = true;
                if (vertical) {
                    r.verticalClimb = true;
                    r.V_verticalFrom = std::min(r.V_verticalFrom, p->V);
                    continue;
                }
                Vr.push_back(p->V);
                roc.push_back(-p->V * sg);  // минимум −ROC
                r.sinGammaMax = std::max(r.sinGammaMax, sg);
            }
        }
    if (Vp.size() >= 3) {
        auto [vmp, pmin] = tableMinimum(Vp, P);
        r.V_minP = vmp;
        r.Pmin = pmin;
        auto [vbr, pv] = tableMinimum(Vp, PoV);
        r.V_bestRange = vbr;
        r.PoverV_min = pv;
        if (usableEnergyJ > 0 && pmin > 0) r.endurance_s = usableEnergyJ / pmin;
        if (usableEnergyJ > 0 && pv > 0) r.range_m = usableEnergyJ / pv;
        if (Vr.size() >= 3 && !r.verticalClimb) {
            auto [vr, mroc] = tableMinimum(Vr, roc);
            r.V_roc = vr;
            r.rocMax = -mroc;
        } else {
            r.V_roc = r.rocMax = std::numeric_limits<double>::quiet_NaN();
        }
    }
    r.ok = true;
    return r;
}

namespace {

double totalMass(const Aircraft& ac, const FlightCondition& fc, double override_) {
    if (override_ > 0) return override_;
    return ac.masses.empty() ? 0 : computeMassProperties(ac, fc).mass;
}

// Предел нагрузки мотора ротора: опция motorPowerMaxW (Вт, электрическая мощность мотора с регулятором),
// иначе паспортный maxCurrent мотора (А, ток мотора — как в electric). value = 0 — предела нет.
struct RotorLimit {
    double value = 0;
    bool current = false;  // true — предел по току мотора, false — по электрической мощности
};
RotorLimit rotorLimit(const Aircraft& ac, const Rotor& r, const std::map<std::string, std::string>& o) {
    RotorLimit l;
    const double opt = optNum(o, "motorPowerMaxW", 0);
    if (opt > 0) { l.value = opt; return l; }
    for (const auto& m : ac.motors)
        if (m.id == r.motorId && m.maxCurrent > 0) { l.value = m.maxCurrent; l.current = true; }
    return l;
}
// Нагрузка ротора в той же величине, что и предел.
double rotorLoad(const Aircraft& ac, const RotorEval& re, const RotorLimit& l) {
    if (!l.current) return re.electricPower;
    if (re.electricModel) return re.electric.currentMotor;
    // привод по постоянному КПД: ток мотора ≈ P_эл / U_ном (без модели мотора — оценка)
    const double U = ac.batteries.empty() ? 0 : ac.batteries.front().nominalVoltage;
    return U > 0 ? re.electricPower / U : 0;
}

// Руль тангажа для балансировки CLmax: первый симметричный руль (gainSym ≠ 0) не на крыле —
// горизонтальное или V-оперение, канард. Ключ как в trim: "<name>_sym".
struct PitchControl {
    std::string key;
    double lo = 0, hi = 0;  // градусы
};
std::optional<PitchControl> pitchControl(const Aircraft& ac) {
    for (const auto& srf : ac.surfaces) {
        if (srf.role == SurfaceRole::Wing) continue;
        for (const auto& c : srf.controls)
            if (c.gainSym != 0) return PitchControl{c.name + "_sym", c.minDeg, c.maxDeg};
    }
    return std::nullopt;
}

// CL аппарата при Cm(ЦТ) = 0 подбором руля тангажа (бисекция). trimmable = false, если в пределах руля
// Cm не меняет знак: при этом α балансировка невозможна.
double trimmedCL(const Aircraft& ac, FlightCondition fc, const EvalOptions& eo, const PitchControl& pc, bool& trimmable) {
    auto eval = [&](double d) {
        fc.controlsDeg[pc.key] = d;
        return evaluateAircraft(ac, fc, eo).pr.coeffs;
    };
    double lo = pc.lo, hi = pc.hi;
    Coefficients cLo = eval(lo), cHi = eval(hi);
    trimmable = (cLo.Cm <= 0) != (cHi.Cm <= 0);
    if (!trimmable) return std::abs(cLo.Cm) < std::abs(cHi.Cm) ? cLo.CL : cHi.CL;
    Coefficients cm = cLo;
    for (int it = 0; it < 14; ++it) {
        const double mid = 0.5 * (lo + hi);
        cm = eval(mid);
        if ((cm.Cm <= 0) == (cLo.Cm <= 0)) { lo = mid; cLo = cm; }
        else hi = mid;
    }
    return cm.CL;
}

// CLmax по развёртке α (поверхности и тела, без роторов, с вязкой поправкой). С рулём тангажа — CLmax
// сбалансированного аппарата (Cm относительно ЦТ = 0, потеря на балансировку оперением учтена);
// trimLimited = true, если развёртку остановил предел руля, а не срыв.
double findCLmax(const Aircraft& ac, FlightCondition fc, EvalOptions eo, double aMax, bool& reachedEnd, bool& localStall,
                 const ProgressSink& sink, const std::optional<PitchControl>& pc, bool& trimLimited) {
    eo.rotors = false;
    eo.slipstream = false;
    if (pc) eo.refMode = "cg";
    double best = -1e30, bestA = 0;
    reachedEnd = true;
    localStall = false;
    trimLimited = false;
    double prev = -1e30;
    auto clAt = [&](double a, bool& ok) {
        fc.alphaDeg = a;
        ok = true;
        if (pc) return trimmedCL(ac, fc, eo, *pc, ok);
        AircraftEval ev = evaluateAircraft(ac, fc, eo);
        for (const auto& f : ev.pr.findings)
            if (f.code == "local_stall") localStall = true;
        return ev.pr.coeffs.CL;
    };
    for (double a = 0; a <= aMax + 1e-9; a += 1.0) {
        if (sink.isCancelled()) break;
        bool ok = true;
        const double cl = clAt(a, ok);
        if (!ok) { trimLimited = true; reachedEnd = false; break; }
        if (cl > best) { best = cl; bestA = a; }
        if (cl < prev - 1e-4) { reachedEnd = false; break; }  // за максимумом
        prev = cl;
    }
    // уточнение у максимума шагом 0.25°
    for (double a = bestA - 0.75; a <= bestA + 0.75 + 1e-9; a += 0.25) {
        if (a < 0 || sink.isCancelled()) continue;
        bool ok = true;
        const double cl = clAt(a, ok);
        if (ok) best = std::max(best, cl);
    }
    return best;
}

class PerformanceSolver final : public ISolver {
public:
    const SolverInfo& info() const override {
        static const SolverInfo i = makeInfo(
            "performance", "Лётные характеристики (самолётный режим)",
            "Балансировка по сетке скоростей (trim), поляра CL–CD, Vs по CLmax, Kmax, P(V), V мин. мощности, "
            "продолжительность и дальность по энергии АКБ, скороподъёмность по избытку тяги",
            CapTrim | CapRotor | CapSurface3D | CapViscous, kPerfVersion,
            std::vector<SolverInfo::Option>{
                makeOption("vMin", "V мин., м/с", "", "пусто — 1,1·Vs"),
                makeOption("vMax", "V макс., м/с", "35", ""),
                makeOption("vStep", "Шаг V, м/с", "1", ""),
                makeOption("alphaMaxDeg", "α макс. для CLmax, °", "20", ""),
                makeOption("reserve", "Резерв энергии", "0.2", "доля энергии АКБ, которую не расходуют"),
                makeOption("mass", "Масса, кг", "", "если в проекте нет масс"),
                makeOption("allocation", "Распределение тяги лишних роторов", "minpower",
                           "minpower — минимум P_эл при тяге ≥ 0; minnorm — шаг минимальной нормы (зависит от начального приближения)"),
                makeOption("allocTol", "Точность распределения по мощности", "1e-3",
                           "доля P: остановка спуска; 1e-4 — без шума по гладким параметрам (σ 0.002 Вт против 0.06…0.2), но примерно вдвое дольше"),
                makeOption("rotorSet", "Работающие роторы", "all", "all — все; auto — набор с наименьшей мощностью; id через запятую"),
                makeOption("motorPowerMaxW", "Макс. эл. мощность мотора, Вт", "",
                           "пусто — паспортный maxCurrent мотора (ток); без него — только предел оборотов модели electric"),
                makeOption("driveEfficiency", "КПД мотор+ESC", "0.85", ""),
                makeOption("nSpanWing", "Панелей по размаху (крыло)", "16", ""),
                makeOption("nChord", "Панелей по хорде", "4", ""),
                makeOption("nPsi", "Точек по азимуту", "12", "")});
        return i;
    }

    PointResult solvePoint(const Aircraft& ac, const FlightCondition& fc, const std::map<std::string, std::string>& o,
                           const ProgressSink& sink) override {
        PointResult pr;
        pr.condition = fc;
        try {
            std::map<std::string, std::string> oo = o;
            if (!oo.count("nSpanWing")) oo["nSpanWing"] = "16";
            if (!oo.count("nSpanOther")) oo["nSpanOther"] = "8";
            if (!oo.count("nChord")) oo["nChord"] = "4";
            if (!oo.count("nPsi")) oo["nPsi"] = "12";
            if (!oo.count("driveEfficiency")) oo["driveEfficiency"] = "0.85";
            oo["fields"] = "0";
            EvalOptions eo = evalOptionsFrom(oo, "trim");
            TrimOptions to;
            to.allocation = optStr(o, "allocation", "minpower") == "minnorm" ? TrimOptions::Allocation::MinNorm
                                                                             : TrimOptions::Allocation::MinPower;
            to.allocTolRel = optNum(o, "allocTol", 1e-3);
            to.massOverride = optNum(o, "mass", 0);

            const double m = totalMass(ac, fc, to.massOverride);
            if (!(m > 0)) {
                pr.status = Status::InvalidInput;
                pr.messages.push_back(makeMessage(Message::Level::Error, "performance: нет масс аппарата (задайте masses или опцию mass)"));
                return pr;
            }
            const double S = ac.refArea, W = m * kG, rho = fc.atm.rho;
            if (!(S > 0)) {
                pr.status = Status::InvalidInput;
                pr.messages.push_back(makeMessage(Message::Level::Error, "performance: refArea = 0"));
                return pr;
            }
            const double AR = ac.refSpan > 0 ? ac.refSpan * ac.refSpan / S : 0;

            // 1) CLmax и Vs (два прохода: Re при оценке Vs)
            bool atEnd = false, lstall = false, trimLim = false, atEndU = false, trimLimU = false;
            const std::optional<PitchControl> pc = pitchControl(ac);
            const double aMax = optNum(o, "alphaMaxDeg", 20);
            FlightCondition f0 = fc;
            f0.airspeed = 15;
            double CLmax = findCLmax(ac, f0, eo, aMax, atEnd, lstall, sink, pc, trimLim);
            double Vs = CLmax > 0 ? std::sqrt(2 * W / (rho * S * CLmax)) : 0;
            if (Vs > 0) {
                f0.airspeed = Vs;
                CLmax = findCLmax(ac, f0, eo, aMax, atEnd, lstall, sink, pc, trimLim);
                Vs = std::sqrt(2 * W / (rho * S * CLmax));
            }
            // CLmax без балансировки — для сравнения (потеря на балансировку)
            const double CLmaxU = pc ? findCLmax(ac, f0, eo, aMax, atEndU, lstall, sink, std::nullopt, trimLimU) : CLmax;
            sink.report(0.1, "CLmax");
            if (!pc)
                pr.messages.push_back(makeMessage(Message::Level::Warning,
                    "performance: нет руля тангажа на оперении — CLmax и Vs без балансировки (верхняя оценка)"));
            if (trimLim)
                pr.messages.push_back(makeMessage(Message::Level::Warning,
                    "performance: CLmax ограничен пределом руля тангажа, а не срывом — Vs по балансировке"));
            if (atEnd)
                pr.messages.push_back(makeMessage(Message::Level::Warning,
                    "performance: CL растёт до α макс. — CLmax не достигнут, Vs — верхняя оценка"));

            // 2) сетка скоростей: балансировка, аэродинамика без роторов, избыток тяги
            const double vMin = optNum(o, "vMin", 1.1 * Vs);
            const double vMax = optNum(o, "vMax", 35);
            const double vStep = std::max(optNum(o, "vStep", 1), 0.1);
            std::vector<PerfSample> samples;
            struct PropEta { std::string id; double eta, J, V, T; };
            std::vector<PropEta> propEtaAtV;  // КПД работающих винтов в ближайшей к fc.airspeed точке сетки
            double bestDV = 1e30;
            Polar polar;
            polar.airfoil = "aircraft (trimmed)";
            Polyline pLine, rocLine;
            pLine.name = "P_electric_W(V)";
            rocLine.name = "climbRate_mps(V)";
            const int nV = std::max(1, static_cast<int>(std::floor((vMax - vMin) / vStep + 1e-9)) + 1);
            for (int iv = 0; iv < nV; ++iv) {
                if (sink.isCancelled()) { pr.status = Status::Cancelled; return pr; }
                const double V = vMin + iv * vStep;
                FlightCondition f = fc;
                f.airspeed = V;
                EvalOptions eoT = eo;
                eoT.rotors = true;
                // набор работающих роторов: опция rotorSet (all — все, auto — наименьшая мощность, список id)
                const RotorSetTrim rs = trimWithRotorSet(ac, f, eoT, to, optStr(o, "rotorSet", "all"));
                const TrimResult& tr = rs.trim;
                f = rs.fc;
                PerfSample sp;
                sp.V = V;
                sp.feasible = tr.converged && tr.feasible;
                sp.alphaDeg = tr.alphaDeg;
                sp.powerW = tr.eval.electricPower;
                FlightCondition ft = f;
                ft.alphaDeg = tr.alphaDeg;
                for (const auto& [k, v] : tr.controlsDeg) ft.controlsDeg[k] = v;
                for (const auto& [k, v] : tr.rpm) ft.rotors[k].rpm = v;
                EvalOptions eoA = eo;
                eoA.rotors = false;
                eoA.slipstream = false;
                AircraftEval aero = evaluateAircraft(ac, ft, eoA);
                sp.CL = aero.pr.coeffs.CL;
                sp.CD = aero.pr.coeffs.CD;
                // избыток силы вдоль траектории: включённые роторы на полном газе. Предел оборотов — модель
                // electric (U_м ≤ maxDuty·U_б при Q ∝ ω², калибровка по стенду V6215), дополнительно предел
                // мотора: опция motorPowerMaxW (электрическая мощность) или паспортный maxCurrent (ток мотора).
                // Ротор без мотора с Kv и без предела мощности → ROC не считается (обороты по M_конца нереальны).
                std::map<std::string, double> w, wLo, wHi;
                std::map<std::string, RotorLimit> pLim;
                bool allLimited = true;
                const int nOn = static_cast<int>(std::count_if(tr.eval.rotors.begin(), tr.eval.rotors.end(),
                                                               [](const RotorEval& re) { return re.active; }));
                for (const auto& re : tr.eval.rotors) {
                    if (!re.active) continue;
                    const Rotor* rp = nullptr;
                    for (const auto& r : ac.rotors) if (r.id == re.id) rp = &r;
                    if (!rp) continue;
                    const Motor* mp = nullptr;
                    for (const auto& mo : ac.motors) if (mo.id == rp->motorId) mp = &mo;
                    const RotorLimit lim = rotorLimit(ac, *rp, o);
                    double wl = rotorOmegaMax(ac, *rp, ft.atm.a);
                    if (mp && mp->kv > 0 && !ac.batteries.empty() && re.omega > 0) {
                        // закон винта от точки балансировки: Q(ω) = Q₀·(ω/ω₀)²
                        const ElectricPoint ep = electricPoint(*mp, ac.batteries.front(), re.omega,
                                                               std::max(re.result.torque, 0.0), std::max(nOn, 1), eo.electric);
                        if (ep.omegaMaxUnderLoad > 0) wl = std::min(wl, ep.omegaMaxUnderLoad);
                    } else if (!(lim.value > 0)) {
                        allLimited = false;
                    }
                    w[re.id] = wHi[re.id] = wl;
                    wLo[re.id] = std::min(re.omega, wl);
                    if (lim.value > 0) pLim[re.id] = lim;
                }
                if (sp.feasible && !w.empty() && allLimited) {
                    AircraftEval full = evaluateAircraft(ac, ft, eoT, &w);
                    if (!pLim.empty()) {
                        // параллельная бисекция по роторам с пределом: ток мотора или P_эл(ω) не больше предела
                        for (int it = 0; it < 14; ++it) {
                            bool allOk = true;
                            for (const auto& re : full.rotors) {
                                auto l = pLim.find(re.id);
                                if (l == pLim.end()) continue;
                                if (rotorLoad(ac, re, l->second) > l->second.value) { wHi[re.id] = w[re.id]; allOk = false; }
                                else wLo[re.id] = w[re.id];
                            }
                            if (allOk && it == 0) break;  // предел не достигнут даже на полном газе
                            for (const auto& [id, lim] : pLim) {
                                (void)lim;
                                w[id] = it == 13 ? wLo[id] : 0.5 * (wLo[id] + wHi[id]);
                            }
                            full = evaluateAircraft(ac, ft, eoT, &w);
                        }
                    }
                    const Vec3 dir = -airVelocity(ft).normalized();
                    sp.excessN = (full.aero.force - tr.eval.aero.force).dot(dir);
                    sp.excessValid = true;
                }
                if (sp.feasible && std::abs(V - fc.airspeed) < bestDV) {
                    bestDV = std::abs(V - fc.airspeed);
                    propEtaAtV.clear();
                    for (const auto& re : tr.eval.rotors)
                        // работающий винт с тягой ≤ 0 (авторотация, тормозит) — тоже не в своём режиме: η ≤ 0
                        if (re.active)
                            propEtaAtV.push_back({re.id, re.result.thrust > 0 ? re.result.efficiency : std::min(re.result.efficiency, 0.0),
                                                  re.result.advanceRatio, V, re.result.thrust});
                }
                samples.push_back(sp);
                if (sp.feasible) {
                    polar.points.push_back(makePolarPoint(sp.alphaDeg, sp.CL, sp.CD, aero.pr.coeffs.Cm, 0, 0));
                    pLine.points.push_back({V, 0, 0});
                    pLine.scalar.push_back(sp.powerW);
                }
                sink.report(0.1 + 0.9 * (iv + 1) / nV, "V = " + std::to_string(static_cast<int>(V)) + " м/с");
            }

            double energyWh = 0;
            for (const auto& b : ac.batteries) energyWh += b.energyWh;
            const double reserve = std::clamp(optNum(o, "reserve", 0.2), 0.0, 0.95);
            const double E = energyWh * 3600 * (1 - reserve);
            PerfSummary sm = analyzePerformance(samples, W, rho, S, AR, E);

            pr.polars.push_back(polar);
            pr.lines.push_back(pLine);
            auto& sc = pr.scalars;
            sc["perf_mass_kg"] = m;
            sc["perf_CLmax"] = CLmax;
            sc["perf_CLmax_untrimmed"] = CLmaxU;
            sc["perf_CLmax_trimmed"] = pc ? 1.0 : 0.0;
            sc["perf_CLmax_trim_limited"] = trimLim ? 1.0 : 0.0;
            sc["perf_Vs_mps"] = Vs;
            sc["perf_points_feasible"] = static_cast<double>(polar.points.size());
            sc["perf_points_total"] = static_cast<double>(samples.size());
            if (sm.ok) {
                sc["perf_CD0"] = sm.CD0;
                sc["perf_k"] = sm.k;
                if (sm.e > 0) sc["perf_oswald_e"] = sm.e;
                sc["perf_Kmax"] = sm.Kmax;
                sc["perf_V_Kmax_mps"] = sm.V_Kmax;
                sc["perf_Kmax_fit"] = sm.Kmax_fit;
                sc["perf_V_Kmax_fit_mps"] = sm.V_Kmax_fit;
                if (sm.Pmin > 0) {
                    sc["perf_V_minP_mps"] = sm.V_minP;
                    sc["perf_Pmin_W"] = sm.Pmin;
                    sc["perf_V_bestRange_mps"] = sm.V_bestRange;
                    bool anyExcess = false;
                    double twMax = 0;
                    for (const auto& q : samples)
                        if (q.feasible && q.excessValid) { anyExcess = true; twMax = std::max(twMax, q.excessN / W); }
                    if (anyExcess) sc["perf_excess_thrust_to_weight_max"] = twMax;
                    if (sm.verticalClimb) {
                        sc["perf_vertical_climb_possible"] = 1;
                        sc["perf_V_vertical_from_mps"] = sm.V_verticalFrom;
                        pr.messages.push_back(makeMessage(Message::Level::Info,
                            "performance: с V = " + std::to_string(sm.V_verticalFrom).substr(0, 4) +
                            " м/с избыток тяги не меньше веса — возможен вертикальный подъём; скороподъёмность самолётной "
                            "схемы не определена (perf_rocMax_mps не выводится), смотрите perf_excess_thrust_to_weight_max"));
                    } else if (std::isfinite(sm.rocMax)) {
                        sc["perf_rocMax_mps"] = sm.rocMax;
                        sc["perf_V_roc_mps"] = sm.V_roc;
                        sc["perf_sin_gamma_max"] = sm.sinGammaMax;
                    } else if (!anyExcess) {
                        pr.messages.push_back(makeMessage(Message::Level::Warning,
                            "performance: скороподъёмность не посчитана — у ротора нет мотора с Kv и батареи "
                            "и не задан предел мощности (maxCurrent мотора или опция motorPowerMaxW)"));
                    }
                    // линия ROC(V) по той же формуле (sinγ при L = W·cosγ)
                    const double kk = sm.k > 0 ? sm.k : 0;
                    for (const auto& q : samples) {
                        if (!q.feasible || !q.excessValid) continue;
                        const double e = q.excessN / W, aq = kk * q.CL;
                        double sg = e;
                        if (e < 1 && aq > 1e-12 && 1 - 4 * aq * e >= 0) sg = (1 - std::sqrt(1 - 4 * aq * e)) / (2 * aq);
                        if (e >= 1 || sg >= 1 || (aq > 1e-12 && 1 - 4 * aq * e < 0)) continue;  // вертикальный подъём
                        rocLine.points.push_back({q.V, 0, 0});
                        rocLine.scalar.push_back(q.V * sg);
                    }
                }
                if (sm.endurance_s > 0) sc["perf_endurance_min"] = sm.endurance_s / 60;
                if (sm.range_m > 0) sc["perf_range_km"] = sm.range_m / 1000;
            } else {
                pr.status = Status::NotConverged;
                pr.messages.push_back(makeMessage(Message::Level::Warning, "performance: " + sm.note));
            }
            pr.lines.push_back(rocLine);
            sc["perf_energy_usable_Wh"] = E / 3600;
            // мощность на скорости fc.airspeed — интерполяция по сетке
            for (std::size_t i = 1; i < pLine.points.size(); ++i) {
                const double v0 = pLine.points[i - 1].x, v1 = pLine.points[i].x;
                if (fc.airspeed >= v0 && fc.airspeed <= v1) {
                    const double t = (fc.airspeed - v0) / (v1 - v0);
                    sc["perf_P_at_V_W"] = pLine.scalar[i - 1] + t * (pLine.scalar[i] - pLine.scalar[i - 1]);
                }
            }
            // замечание: запас по сваливанию на заданной скорости (CONTRACT: CL > 0.8·CLmax)
            if (CLmax > 0 && fc.airspeed > 0) {
                const double CLv = 2 * W / (rho * fc.airspeed * fc.airspeed * S);
                sc["perf_CL_at_V"] = CLv;
                if (CLv > 0.8 * CLmax)
                    pr.findings.push_back(makeFinding(DesignFinding::Severity::Warning, "stall_margin_low", "performance",
                        "На скорости " + std::to_string(static_cast<int>(std::lround(fc.airspeed))) +
                            " м/с CL горизонтального полёта больше 0,8·CLmax",
                        "case:" + fc.label, CLv, 0.8 * CLmax, "", "увеличить скорость или площадь крыла, механизация"));
            }
            if (lstall)
                pr.messages.push_back(makeMessage(Message::Level::Info, "performance: на развёртке CLmax есть местный срыв (local_stall)"));
            // замечание: винт работает в крейсере далеко от своего режима (у нулевой тяги) — η_винта < 0,4
            for (const auto& pe : propEtaAtV) {
                sc["perf_prop_eta_" + pe.id] = pe.eta;
                sc["perf_prop_J_" + pe.id] = pe.J;
                if (pe.eta < 0.4) {
                    char t[200];
                    if (pe.T > 0)
                        std::snprintf(t, sizeof t, "Винт %s на %.0f м/с: КПД %.2f при J %.2f — работает у нулевой тяги", pe.id.c_str(),
                                      pe.V, pe.eta, pe.J);
                    else
                        std::snprintf(t, sizeof t, "Винт %s на %.0f м/с: тяга %.2f Н при J %.2f — работает в авторотации (тормозит)",
                                      pe.id.c_str(), pe.V, pe.T, pe.J);
                    pr.findings.push_back(makeFinding(DesignFinding::Severity::Warning, "cruise_propeller_efficiency_low",
                                                      "performance", t, "rotor:" + pe.id, pe.eta, 0.4, "",
                                                      "винт с большим шагом для крейсера, изменяемый шаг или выключение в крейсере"));
                }
            }
        } catch (const std::exception& e) {
            pr.status = Status::Error;
            pr.messages.push_back(makeMessage(Message::Level::Error, std::string("performance: ") + e.what()));
        }
        return pr;
    }
};

}  // namespace

void registerPerformance(SolverRegistry& reg) {
    reg.add(PerformanceSolver().info(), [] { return std::make_unique<PerformanceSolver>(); });
}

}  // namespace vtol::physics
