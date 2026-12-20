// Вихревое кольцо (решатель "vrs"). Модель и допущения — в vtol/physics/vrs.hpp.
#include "vtol/physics/vrs.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <memory>

#include "vtol/physics/aero_eval.hpp"
#include "vtol/physics/trim.hpp"
#include "vtol/physics/util.hpp"

#include "contract_init.hpp"

namespace vtol::physics {

namespace {
const char* kVrsVersion = "0.1.0";
constexpr double kNan = std::numeric_limits<double>::quiet_NaN();

// корни v·√(Vx² + (Vz+v)²) = 1 на v > 0: наибольший (рабочее состояние) или наименьший (ветряк)
double momentumRoot(double Vz, double Vx, bool largest) {
    auto f = [&](double v) { return v * std::sqrt(Vx * Vx + (Vz + v) * (Vz + v)) - 1.0; };
    const double vmax = std::max(3.0, 2.0 * std::abs(Vz) + 3.0);
    const int n = 4000;
    double found = kNan;
    double a = 1e-9, fa = f(a);
    for (int i = 1; i <= n; ++i) {
        const double b = vmax * i / n, fb = f(b);
        if ((fa < 0) != (fb < 0)) {
            double lo = a, hi = b, flo = fa;
            for (int it = 0; it < 80; ++it) {
                const double m = 0.5 * (lo + hi), fm = f(m);
                if ((fm < 0) == (flo < 0)) { lo = m; flo = fm; } else { hi = m; }
            }
            found = 0.5 * (lo + hi);
            if (!largest) return found;
        }
        a = b;
        fa = fb;
    }
    return found;
}
}  // namespace

double vrsInducedVelocity(double Vz, double Vx, bool* empirical) {
    Vx = std::abs(Vx);
    const bool inE = 1.5 * Vx * Vx + (2 * Vz + 3) * (2 * Vz + 3) < 1.0;
    if (empirical) *empirical = inE;
    if (inE) {
        constexpr double a = 0.373, b = 0.991, c = 0.598;
        return Vz * (a * Vz * Vz - b + c * Vx * Vx) - Vz;
    }
    double v = momentumRoot(Vz, Vx, Vz >= -1.5);
    if (!std::isfinite(v)) v = momentumRoot(Vz, Vx, Vz < -1.5);  // единственный корень на другой ветви
    return v;
}

double vrsWakeTransport(double Vz, double Vx, const VrsCriterion& c) {
    const double v = vrsInducedVelocity(Vz, Vx);
    return std::sqrt(c.k * c.k * Vx * Vx + (Vz + v) * (Vz + v));
}

bool vrsInside(double Vz, double Vx, const VrsCriterion& c) { return Vz < 0 && vrsWakeTransport(Vz, Vx, c) < c.critical; }

VrsBand vrsBand(double Vx, const VrsCriterion& c) {
    VrsBand b;
    const double dz = 0.002, zMin = -3.0;
    auto in = [&](double z) { return vrsInside(z, Vx, c); };
    auto refine = [&](double outZ, double inZ) {
        for (int it = 0; it < 60; ++it) {
            const double m = 0.5 * (outZ + inZ);
            if (in(m)) inZ = m; else outZ = m;
        }
        return 0.5 * (outZ + inZ);
    };
    double prevZ = 0;
    bool prevIn = false;
    for (double z = -dz; z >= zMin; z -= dz) {
        const bool cur = in(z);
        if (cur && !prevIn && !b.found) { b.found = true; b.onset = refine(prevZ, z); }
        if (!cur && prevIn && b.found) { b.exit = refine(z, prevZ); return b; }
        prevIn = cur;
        prevZ = z;
    }
    if (b.found) b.exit = zMin;
    return b;
}

RotorVrs rotorVrsCheck(const std::string& id, double thrustHoverN, double rho, double diameter, const Vec3& thrustAxis,
                       const Vec3& airVelGeom, const VrsCriterion& c) {
    RotorVrs r;
    r.id = id;
    r.thrustHoverN = thrustHoverN;
    const double A = kPi * 0.25 * diameter * diameter;
    r.vh = thrustHoverN > 0 && A > 0 ? std::sqrt(thrustHoverN / (2 * rho * A)) : 0;
    const Vec3 n = thrustAxis.normalized();
    // V_z: скорость ротора вдоль оси тяги = −(скорость воздуха)·n
    r.Vz = -airVelGeom.dot(n);
    r.Vx = (airVelGeom - n * airVelGeom.dot(n)).norm();
    if (r.vh > 0) {
        const double z = r.Vz / r.vh, x = r.Vx / r.vh;
        r.inducedRatio = vrsInducedVelocity(z, x);
        r.wakeTransportRatio = std::sqrt(c.k * c.k * x * x + (z + r.inducedRatio) * (z + r.inducedRatio));
        r.inside = z < 0 && r.wakeTransportRatio < c.critical;
    }
    return r;
}

Vec3 vrsAirVelocity(double Vh, double Vd, double pitchDeg) {
    // в горизонтальных осях воздух идёт к хвосту (+x) со скоростью Vh и вверх (+z) со скоростью Vd;
    // тангаж θ (нос вверх) поворачивает аппарат: угол атаки потока α = θ + atan2(Vd, Vh)
    const double V = std::hypot(Vh, Vd);
    if (V < 1e-12) return {};
    const double a = deg2rad(pitchDeg) + std::atan2(Vd, Vh);
    return Vec3{std::cos(a), 0, std::sin(a)} * V;
}

namespace {

struct RotorRef { const Rotor* r; double T; Vec3 axis; };

class VrsSolver final : public ISolver {
public:
    const SolverInfo& info() const override {
        static const SolverInfo i = makeInfo(
            "vrs", "Вихревое кольцо при снижении",
            "v_h по балансировке висения; индуктивная скорость — базовая модель Johnson (NASA TP-2005-213477); "
            "граница — скорость уноса следа < 0,74·v_h (Newman et al.); проверка спусков ArduPilot",
            CapRotor | CapTrim, kVrsVersion,
            std::vector<SolverInfo::Option>{
                makeOption("descentRate", "Скорость снижения, м/с", "0",
                           "вертикальная, + вниз; горизонтальная скорость — airspeed режима"),
                makeOption("pitchDeg", "Тангаж, °", "0", "угол аппарата к горизонту при снижении"),
                makeOption("k", "Вес V_x в критерии", "0.65", "Newman: 1 — исходный, 0,65 — уточнённый (0,60…0,74)"),
                makeOption("critical", "Критическая скорость уноса следа, доли v_h", "0.74", "Newman et al."),
                makeOption("wpSpdDn", "Q_WP_SPD_DN, м/с", "1.5", "снижение в AUTO/RTL/QLAND (по умолчанию ArduPilot 1,5)"),
                makeOption("pilotSpdDn", "Q_PILOT_SPD_DN, м/с", "2.5",
                           "ручное снижение в QHOVER/QLOITER (0 в ArduPilot = Q_PILOT_SPD_UP, по умолчанию 2,5)"),
                makeOption("landFinalSpd", "Q_LAND_FINAL_SPD, м/с", "0.5", "последний участок посадки"),
                makeOption("earlyOnset", "Раннее начало VRS, доли v_h", "0.23",
                           "второй критерий: зона −V_z от earlyOnset до earlyExit при V_x ≤ earlyVxMax (Yeates, лётные испытания, по Johnson TP-2005-213477)"),
                makeOption("earlyExit", "Конец ранней зоны, доли v_h", "1.25", ""),
                makeOption("earlyVxMax", "V_x ранней зоны, доли v_h", "0.67", ""),
                makeOption("vStep", "Шаг горизонтальной скорости, м/с", "0.5", "для линии границы"),
                makeOption("mass", "Масса, кг", "", "если в проекте нет масс"),
                makeOption("nSpanWing", "Панелей по размаху (крыло)", "12", "балансировка висения"),
                makeOption("nChord", "Панелей по хорде", "2", ""),
                makeOption("nPsi", "Точек по азимуту", "8", "")});
        return i;
    }

    PointResult solvePoint(const Aircraft& ac, const FlightCondition& fc, const std::map<std::string, std::string>& o,
                           const ProgressSink& sink) override {
        PointResult pr;
        pr.condition = fc;
        try {
            solve(ac, fc, o, sink, pr);
        } catch (const std::exception& e) {
            pr.status = Status::Error;
            pr.messages.push_back(makeMessage(Message::Level::Error, std::string("vrs: ") + e.what()));
        }
        return pr;
    }

private:
    static void solve(const Aircraft& ac, const FlightCondition& fc, const std::map<std::string, std::string>& o,
                      const ProgressSink& sink, PointResult& pr) {
        VrsCriterion crit;
        crit.k = optNum(o, "k", 0.65);
        crit.critical = optNum(o, "critical", 0.74);
        const double Vd = optNum(o, "descentRate", 0.0), pitch = optNum(o, "pitchDeg", 0.0);
        const double Vh = std::max(fc.airspeed, 0.0);
        // тяга висения роторов: балансировка висения с наклонами режима
        std::map<std::string, std::string> oo = o;
        if (!oo.count("nSpanWing")) oo["nSpanWing"] = "12";
        if (!oo.count("nSpanOther")) oo["nSpanOther"] = "6";
        if (!oo.count("nChord")) oo["nChord"] = "2";
        if (!oo.count("nPsi")) oo["nPsi"] = "8";
        oo["fields"] = "0";
        EvalOptions eo = evalOptionsFrom(oo, "trim");
        FlightCondition fh = fc;
        fh.airspeed = 0;
        fh.alphaDeg = 0;
        fh.betaDeg = 0;
        fh.windSpeed = 0;
        TrimOptions to;
        to.massOverride = optNum(o, "mass", 0);
        sink.report(0.05, "балансировка висения");
        const TrimResult tr = trimAircraft(ac, fh, eo, to);
        if (!tr.converged || !tr.feasible) {
            pr.status = Status::NotConverged;
            pr.messages.push_back(makeMessage(Message::Level::Error,
                                              "vrs: нет балансировки висения (нужны массы или опция mass): " + tr.note));
            return;
        }
        const double rho = fc.atm.rho;
        std::vector<RotorRef> rotors;
        for (const auto& r : ac.rotors)
            for (const auto& re : tr.eval.rotors)
                if (re.id == r.id && re.active && re.result.thrust > 0)
                    rotors.push_back({&r, re.result.thrust, rotorPose(r, rotorTilt(r, fc)).axis});
        if (rotors.empty()) {
            pr.status = Status::InvalidInput;
            pr.messages.push_back(makeMessage(Message::Level::Error, "vrs: в висении нет работающих роторов"));
            return;
        }
        pr.scalars["mass_kg"] = tr.mass.mass;
        double vhMax = 0;
        for (const auto& rr : rotors)
            vhMax = std::max(vhMax, std::sqrt(rr.T / (2 * rho * kPi * 0.25 * rr.r->diameter * rr.r->diameter)));

        // ранний критерий (лётные данные Yeates): прямоугольник −V_z/v_h ∈ [on, end], V_x/v_h ≤ xMax
        const double eOn = optNum(o, "earlyOnset", 0.23), eEnd = optNum(o, "earlyExit", 1.25), eVx = optNum(o, "earlyVxMax", 0.67);
        auto earlyInside = [&](const RotorVrs& c) {
            if (c.vh <= 0) return false;
            const double z = -c.Vz / c.vh, x = c.Vx / c.vh;
            return z >= eOn && z <= eEnd && x <= eVx;
        };
        auto checkAll = [&](double h, double d, std::vector<RotorVrs>* out, bool early = false) {
            const Vec3 va = vrsAirVelocity(h, d, pitch);
            bool any = false;
            for (const auto& rr : rotors) {
                RotorVrs c = rotorVrsCheck(rr.r->id, rr.T, rho, rr.r->diameter, rr.axis, va, crit);
                c.ducted = rr.r->ducted;
                any |= early ? earlyInside(c) : c.inside;
                if (out) out->push_back(c);
            }
            return any;
        };
        // наименьшее снижение (и выход из зоны) при горизонтальной скорости h
        auto band = [&](double h, bool early = false) {
            VrsBand b;
            const double dMax = 3.0 * vhMax, step = std::max(0.01, 0.004 * vhMax);
            auto refine = [&](double outD, double inD) {
                for (int it = 0; it < 50; ++it) {
                    const double m = 0.5 * (outD + inD);
                    if (checkAll(h, m, nullptr, early)) inD = m; else outD = m;
                }
                return 0.5 * (outD + inD);
            };
            double prev = 0;
            bool prevIn = checkAll(h, 0, nullptr, early);
            for (double d = step; d <= dMax; d += step) {
                const bool cur = checkAll(h, d, nullptr, early);
                if (cur && !prevIn && !b.found) { b.found = true; b.onset = refine(prev, d); }
                if (!cur && prevIn && b.found) { b.exit = refine(d, prev); return b; }
                prevIn = cur;
                prev = d;
            }
            if (b.found) b.exit = dMax;
            return b;
        };

        // текущая точка
        std::vector<RotorVrs> cur;
        const bool insideNow = checkAll(Vh, Vd, &cur);
        for (const auto& c : cur) {
            pr.scalars["vrs_vh_" + c.id + "_mps"] = c.vh;
            pr.scalars["vrs_thrust_hover_" + c.id + "_N"] = c.thrustHoverN;
            pr.scalars["vrs_Vz_" + c.id + "_mps"] = c.Vz;
            pr.scalars["vrs_Vx_" + c.id + "_mps"] = c.Vx;
            pr.scalars["vrs_induced_ratio_" + c.id] = c.inducedRatio;
            pr.scalars["vrs_wake_ratio_" + c.id] = c.wakeTransportRatio;
            pr.scalars["vrs_inside_" + c.id] = c.inside ? 1 : 0;
            pr.scalars["vrs_inside_early_" + c.id] = earlyInside(c) ? 1 : 0;
            if (c.ducted)
                pr.messages.push_back(makeMessage(Message::Level::Warning,
                                                  "vrs: " + c.id + " — импеллер, граница VRS для него не проверена"));
        }
        pr.scalars["vrs_inside"] = insideNow ? 1 : 0;
        const bool insideEarly = checkAll(Vh, Vd, nullptr, true);
        pr.scalars["vrs_inside_early"] = insideEarly ? 1 : 0;
        pr.scalars["vrs_descent_rate_mps"] = Vd;
        pr.scalars["vrs_k"] = crit.k;
        pr.scalars["vrs_critical"] = crit.critical;

        // граница по горизонтальной скорости
        sink.report(0.5, "граница вихревого кольца");
        Polyline onsetLine, exitLine, earlyLine;
        onsetLine.name = "vrs_boundary_onset";
        exitLine.name = "vrs_boundary_exit";
        earlyLine.name = "vrs_boundary_onset_early";
        const double vStep = std::max(0.05, optNum(o, "vStep", 0.5));
        const double hMax = std::ceil(1.5 * vhMax / vStep) * vStep;
        for (double h = 0; h <= hMax + 1e-9; h += vStep) {
            if (sink.isCancelled()) { pr.status = Status::Cancelled; return; }
            const VrsBand be = band(h, true);
            if (be.found) {
                earlyLine.points.push_back({h, be.onset, 0});
                earlyLine.scalar.push_back(be.onset);
            }
            const VrsBand b = band(h);
            if (!b.found) continue;
            onsetLine.points.push_back({h, b.onset, 0});
            onsetLine.scalar.push_back(b.onset);
            exitLine.points.push_back({h, b.exit, 0});
            exitLine.scalar.push_back(b.exit);
        }
        pr.lines.push_back(onsetLine);
        pr.lines.push_back(exitLine);
        pr.lines.push_back(earlyLine);
        // горизонтальная скорость, начиная с которой зоны нет (бисекция по h)
        {
            double lo = 0, hi = 2.0 * vhMax;
            if (band(lo).found && !band(hi).found) {
                for (int it = 0; it < 40; ++it) {
                    const double m = 0.5 * (lo + hi);
                    if (band(m).found) lo = m; else hi = m;
                }
                pr.scalars["vrs_free_above_horizontal_mps"] = 0.5 * (lo + hi);
            }
        }
        const VrsBand atVh = band(Vh), at0 = band(0), at0E = band(0, true);
        if (at0E.found) pr.scalars["vrs_onset_vertical_early_mps"] = at0E.onset;
        if (atVh.found) {
            pr.scalars["vrs_onset_descent_mps"] = atVh.onset;
            pr.scalars["vrs_exit_descent_mps"] = atVh.exit;
        }
        if (!at0.found) return;  // вертикально зоны нет (сильный наклон аппарата/винтов)
        pr.scalars["vrs_onset_vertical_mps"] = at0.onset;
        pr.scalars["vrs_exit_vertical_mps"] = at0.exit;

        // спуски ArduPilot (вертикальные)
        const double wp = optNum(o, "wpSpdDn", 1.5), pilot = optNum(o, "pilotSpdDn", 2.5),
                     fin = optNum(o, "landFinalSpd", 0.5);
        const double planned = std::max({wp, pilot, fin});
        pr.scalars["vrs_planned_descent_max_mps"] = planned;
        pr.scalars["vrs_margin_vertical"] = planned > 0 ? at0.onset / planned : kNan;
        if (at0E.found) pr.scalars["vrs_margin_vertical_early"] = planned > 0 ? at0E.onset / planned : kNan;
        auto fmt = [](double v) { char b[32]; std::snprintf(b, sizeof b, "%.2f", v); return std::string(b); };
        if (insideNow)
            pr.findings.push_back(makeFinding(
                DesignFinding::Severity::Critical, "vortex_ring_risk", "hover",
                "В этом режиме (снижение " + fmt(Vd) + " м/с при " + fmt(Vh) + " м/с вперёд) винты в вихревом кольце",
                "case:" + fc.label, Vd, atVh.found ? atVh.onset : 0, "м/с",
                "снижаться медленнее или с горизонтальной скоростью больше " +
                    fmt(pr.scalars.count("vrs_free_above_horizontal_mps") ? pr.scalars["vrs_free_above_horizontal_mps"] : vhMax) +
                    " м/с"));
        else if (insideEarly)
            pr.findings.push_back(makeFinding(
                DesignFinding::Severity::Warning, "vortex_ring_risk", "hover",
                "В этом режиме (снижение " + fmt(Vd) + " м/с при " + fmt(Vh) +
                    " м/с вперёд) винты в зоне раннего начала вихревого кольца (по лётным данным), до границы Newman/Drees ещё есть запас",
                "case:" + fc.label, Vd, at0E.found ? at0E.onset : 0, "м/с", "снижаться медленнее или с горизонтальной скоростью"));
        if (planned >= at0.onset)
            pr.findings.push_back(makeFinding(
                DesignFinding::Severity::Critical, "vortex_ring_risk", "hover",
                "Заданная скорость вертикального снижения " + fmt(planned) + " м/с не меньше начала вихревого кольца " +
                    fmt(at0.onset) + " м/с",
                "aircraft", planned, at0.onset, "м/с", "уменьшить Q_WP_SPD_DN / Q_PILOT_SPD_DN"));
        else if (at0E.found && planned >= at0E.onset)
            pr.findings.push_back(makeFinding(
                DesignFinding::Severity::Warning, "vortex_ring_risk", "hover",
                "Заданная скорость вертикального снижения " + fmt(planned) + " м/с — между ранним началом вихревого кольца " +
                    fmt(at0E.onset) + " м/с (лётные данные) и началом по Newman/Drees " + fmt(at0.onset) +
                    " м/с: запас ×" + fmt(at0E.onset / planned) + "…×" + fmt(at0.onset / planned),
                "aircraft", planned, at0E.onset, "м/с", "уменьшить Q_WP_SPD_DN / Q_PILOT_SPD_DN"));
        sink.report(1.0, "готово");
    }
};

}  // namespace

void registerVrs(SolverRegistry& reg) {
    reg.add(VrsSolver().info(), [] { return std::make_unique<VrsSolver>(); });
}

}  // namespace vtol::physics
