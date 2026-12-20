// Переход висение ↔ крейсер (transition.hpp, решатель "transition") против независимых эталонов.
//  1) Разбор .param ArduPilot (файл пользователя) и значения по умолчанию ArduPilot 4.7.
//  2) Логика ArduPilot по времени (SLT_Transition, Tiltrotor): AIRSPEED_WAIT → TIMER при V > AIRSPEED_MIN;
//     у квадроплана TIMER длится Q_TRANSITION_MS, газ VTOL спадает линейно; у tiltrotor TIMER кончается, когда
//     наклон достиг крейсерского (оставшиеся градусы / Q_TILT_RATE_DN); наклон в AIRSPEED_WAIT ≤ Q_TILT_MAX;
//     тангаж AIRSPEED_WAIT в ±Q_TRAN_PIT_MAX; торможение обратного перехода ≤ 1,5·Q_TRANS_DECEL; тангаж в
//     огибающей Q_BACKTRANS_MS.
//  3) Согласованность с балансировкой (trim — независимый решатель, не 6DOF): установившееся висение и
//     крейсер под автопилотом дают ту же мощность и обороты, что балансировка.
//  4) Вторая схема — квадроплан (4 подъёмных винта + толкающий): подъёмные выключены в самолёте, толкающий
//     выключен в висении; находка transition_not_completed при недостижимой AIRSPEED_MIN.
//  5) Tilt-tri ред. 7.4 с параметрами пользователя: переход туда и обратно без касания земли.
#include <cmath>
#include <cstdio>

#include "support/check.hpp"
#include "support/project_json.hpp"
#include "support/solver_registry.hpp"
#include "vtol/physics/aero_eval.hpp"
#include "vtol/physics/transition.hpp"
#include "vtol/physics/trim.hpp"

using namespace vtol;
using namespace vtol::physics;
namespace T = vtol::test;

namespace {

WingSection section(double x, double y, double z, double chord, const std::string& airfoil) {
    WingSection s;
    s.leadingEdge = {x, y, z};
    s.chord = chord;
    s.airfoil.name = airfoil;
    return s;
}
ControlSurface control(const std::string& name, double hinge, double gs, double ga, double lim) {
    ControlSurface c;
    c.name = name;
    c.hingeChordFrac = hinge;
    c.etaStart = 0;
    c.etaEnd = 1;
    c.minDeg = -lim;
    c.maxDeg = lim;
    c.gainSym = gs;
    c.gainAnti = ga;
    return c;
}
Rotor rotor(const std::string& id, const Vec3& hub, const Vec3& axis, int spin, double D, double pitch, const std::string& motor) {
    Rotor r;
    r.id = id;
    r.hub = hub;
    r.thrustAxisCruise = axis;
    r.tiltPivot = hub;
    r.tiltMinDeg = r.tiltMaxDeg = 0;
    r.diameter = D;
    r.pitchInch = pitch;
    r.spin = spin;
    r.motorId = motor;
    return r;
}

// Квадроплан (вторая схема): крыло λ 8 (b 2 м, c 0,25 м) с элеронами, ГО с рулём высоты, киль с рулём
// направления; 4 подъёмных винта 12×4,5 на балках (x 0,2 и 0,86, y ±0,45), толкающий 10×7 за хвостом.
// 3,2 кг распределены (моменты инерции), ЦТ x ≈ 0,53.
Aircraft quadplane() {
    Aircraft ac;
    ac.name = "квадроплан (тест перехода)";
    ac.refArea = 0.5;
    ac.refChord = 0.25;
    ac.refSpan = 2.0;
    LiftingSurface w;
    w.id = "wing";
    w.role = SurfaceRole::Wing;
    w.sections = {section(0.45, 0, 0, 0.25, "NACA 2412"), section(0.45, 1.0, 0, 0.25, "NACA 2412")};
    ControlSurface ail = control("aileron", 0.75, 0, 1, 20);
    ail.etaStart = 0.6;
    w.controls.push_back(ail);
    ac.surfaces.push_back(w);
    LiftingSurface h;
    h.id = "htail";
    h.role = SurfaceRole::HorizontalTail;
    h.sections = {section(1.25, 0, 0.05, 0.16, "NACA 0012"), section(1.25, 0.35, 0.05, 0.16, "NACA 0012")};
    h.controls.push_back(control("elevator", 0.65, 1, 0, 25));
    ac.surfaces.push_back(h);
    LiftingSurface v;
    v.id = "fin";
    v.role = SurfaceRole::VerticalTail;
    v.mirrorY = false;
    v.sections = {section(1.2, 0, 0.05, 0.2, "NACA 0012"), section(1.25, 0, 0.35, 0.14, "NACA 0012")};
    v.controls.push_back(control("rudder", 0.65, 1, 0, 25));
    ac.surfaces.push_back(v);
    const Vec3 up{0, 0, 1};
    ac.rotors.push_back(rotor("lift_fr", {0.20, 0.45, 0.06}, up, 1, 0.305, 4.5, "lift"));
    ac.rotors.push_back(rotor("lift_fl", {0.20, -0.45, 0.06}, up, -1, 0.305, 4.5, "lift"));
    ac.rotors.push_back(rotor("lift_rl", {0.86, -0.45, 0.06}, up, 1, 0.305, 4.5, "lift"));
    ac.rotors.push_back(rotor("lift_rr", {0.86, 0.45, 0.06}, up, -1, 0.305, 4.5, "lift"));
    ac.rotors.push_back(rotor("pusher", {1.40, 0, 0.02}, {-1, 0, 0}, 1, 0.254, 7, "push"));
    Motor ml;
    ml.id = "lift";
    ml.kv = 700;
    Motor mp;
    mp.id = "push";
    mp.kv = 900;
    ac.motors = {ml, mp};
    Battery b;
    b.id = "4s";
    b.nominalVoltage = 14.8;
    b.maxVoltage = 16.8;
    b.minVoltage = 13.2;
    ac.batteries.push_back(b);
    ac.masses = {T::pointMass("нос", 0.85, {0.10, 0, 0}),          T::pointMass("крыло пр.", 0.35, {0.55, 0.55, 0}),
                 T::pointMass("крыло лев.", 0.35, {0.55, -0.55, 0}), T::pointMass("моторы перед.", 0.30, {0.20, 0, 0.06}),
                 T::pointMass("моторы задн.", 0.30, {0.86, 0, 0.06}), T::pointMass("хвост", 0.30, {1.30, 0, 0.08}),
                 T::pointMass("центр", 0.75, {0.60, 0, -0.03})};
    double m = 0, x = 0;
    for (const auto& mi : ac.masses) { m += mi.mass; x += mi.mass * mi.position.x; }
    ac.refPoint = {x / m, 0, 0};
    return ac;
}

EvalOptions coarse() {
    std::map<std::string, std::string> o{{"nSpanWing", "8"}, {"nSpanOther", "4"}, {"nChord", "2"}, {"nPsi", "6"}, {"fields", "0"}};
    return evalOptionsFrom(o, "trim");
}

const SimSample* at(const TransitionResult& r, double t) {
    const SimSample* best = nullptr;
    for (const auto& s : r.sim.samples)
        if (!best || std::abs(s.t - t) < std::abs(best->t - t)) best = &s;
    return best;
}

double meanRpm(const SimSample& s, const std::vector<std::string>& ids) {
    double a = 0;
    for (const auto& id : ids) { auto it = s.rpm.find(id); a += it == s.rpm.end() ? 0.0 : it->second; }
    return a / ids.size();
}

}  // namespace

int main() {
    try {
        VT_SECTION("Параметры ArduPilot: файл пользователя и значения по умолчанию");
        const auto userParams = parseArduParamFile(T::readFile(T::dataDir() + "/params/VTOL_rev7_ArduPilot.param"));
        const ArduTransitionParams up = arduTransitionParams(userParams);
        {
            T::near("Q_TILT_MAX", up.tiltMaxDeg, 45, 0);
            T::near("Q_TILT_RATE_UP", up.tiltRateUpDegS, 40, 0);
            T::near("Q_TILT_RATE_DN", up.tiltRateDnDegS, 40, 0);
            T::near("Q_TILT_TYPE (2 — вектор рыскания)", up.tiltType, 2, 0);
            T::near("Q_TILT_YAW_ANGLE", up.tiltYawAngleDeg, 8, 0);
            T::near("Q_TRANSITION_MS", up.transitionMs, 5000, 0);
            T::near("Q_ASSIST_SPEED", up.assistSpeed, 16, 0);
            T::near("AIRSPEED_MIN", up.airspeedMin, 19, 0);
            T::near("AIRSPEED_CRUISE", up.airspeedCruise, 20, 0);
            T::near("Q_M_SPIN_MAX", up.spinMax, 0.92, 0);
            T::near("Q_M_SPIN_MIN", up.spinMin, 0.12, 0);
            // нет в файле — значения по умолчанию ArduPilot 4.7 (quadplane.cpp, tiltrotor.cpp)
            T::near("Q_BACKTRANS_MS по умолчанию", up.backtransMs, 3000, 0);
            T::near("Q_TRANS_DECEL по умолчанию", up.transDecel, 2.0, 0);
            T::near("Q_TRAN_PIT_MAX по умолчанию", up.tranPitMaxDeg, 3, 0);
            const auto qgc = parseArduParamFile("# QGC\n1\t1\tQ_TILT_MAX\t50\t9\n1\t1\tQ_A_ANGLE_MAX\t2500\t4\n");
            const ArduTransitionParams q = arduTransitionParams(qgc);
            T::near("формат QGC: Q_TILT_MAX", q.tiltMaxDeg, 50, 0);
            T::near("формат QGC: Q_A_ANGLE_MAX сантиградусы → °", q.angleMaxDeg, 25, 0);
        }

        VT_SECTION("Квадроплан (вторая схема): переход вперёд по логике SLT_Transition");
        const Aircraft qp = quadplane();
        ArduTransitionParams qpAp;
        qpAp.airspeedMin = 13;
        qpAp.airspeedCruise = 16;
        qpAp.transitionMs = 3000;
        {
            TransitionOptions to;
            to.ap = qpAp;
            to.profile = "forward";
            to.hoverHoldS = 1.0;
            to.cruiseHoldS = 2.0;
            to.tMaxS = 20;
            to.sim.eval = coarse();
            to.sim.dt = 0.02;
            to.sim.outputEvery = 1;
            const TransitionResult r = simulateTransition(qp, FlightCondition{}, to);
            std::printf("     %s; оценок сил %d; TIMER %.2f с, DONE %.2f с\n", r.note.c_str(), r.sim.evaluations, r.tTimer, r.tDone);
            T::truth("расчёт без ошибки и без земли", r.ok);
            T::truth("классификация: 4 VTOL, 1 вперёд, поворотных нет",
                     r.rotorsVtol.size() == 4 && r.rotorsForward.size() == 1 && r.rotorsTilt.empty());
            T::truth("переход вперёд завершён (DONE)", r.forwardDone);
            T::near("AIRSPEED_WAIT начат в конце висения, с", r.tForwardStart, 1.0, 0.021);
            const SimSample* sT = at(r, r.tTimer);
            T::within("V в начале TIMER: > AIRSPEED_MIN и не больше чем на шаг", sT ? sT->airspeed : NAN, 13.0, 13.4);
            T::near("TIMER длится Q_TRANSITION_MS = 3 с (без поворотных роторов)", r.tDone - r.tTimer, 3.0, 0.021);
            // газ VTOL в TIMER спадает линейно: тяга ∝ rpm² → средний rpm² в середине ≈ ½ начального
            const std::vector<std::string> lift{"lift_fr", "lift_fl", "lift_rl", "lift_rr"};
            const SimSample* s0 = at(r, r.tTimer + 0.02);
            const SimSample* sm = at(r, r.tTimer + 1.5);
            double r0 = 0, rm = 0;
            for (const auto& id : lift) { r0 += std::pow(s0->rpm.at(id), 2); rm += std::pow(sm->rpm.at(id), 2); }
            T::within("TIMER: Σrpm² в середине / в начале ≈ 0,5 (линейный спад газа)", rm / r0, 0.40, 0.60);
            // самолёт: подъёмные остановлены, толкающий работает; висение: толкающий остановлен
            const SimSample* sF = at(r, r.tDone + 1.0);
            T::near("самолёт: подъёмные винты остановлены (средн. об/мин)", meanRpm(*sF, lift), 0, 1e-9);
            T::truth("самолёт: толкающий работает", sF->rpm.at("pusher") > 1000);
            const SimSample* sH = at(r, 0.5);
            T::near("висение: толкающий остановлен", sH->rpm.count("pusher") ? sH->rpm.at("pusher") : 0.0, 0, 1e-9);
            // тангаж AIRSPEED_WAIT в ±Q_TRAN_PIT_MAX (заданный; фактический — с допуском регулятора 1,5°)
            double thMaxAw = 0;
            for (std::size_t i = 0; i < r.sim.samples.size(); ++i)
                if (r.phase[i] == TransitionPhase::AirspeedWait) thMaxAw = std::max(thMaxAw, std::abs(r.sim.samples[i].thetaDeg));
            T::within("AIRSPEED_WAIT: |θ| ≤ Q_TRAN_PIT_MAX + 1,5°", thMaxAw, 0, 4.5);
            T::within("потеря высоты при переходе вперёд, м", to.height0 - r.fwdHeightMin, -1e9, 1.5);
        }

        VT_SECTION("Квадроплан: крейсер под автопилотом = балансировка (trim — независимый решатель)");
        {
            TransitionOptions to;
            to.ap = qpAp;
            to.profile = "back";
            to.cruiseHoldS = 3.0;
            to.tMaxS = 3.0;
            to.sim.eval = coarse();
            const TransitionResult r = simulateTransition(qp, FlightCondition{}, to);
            const SimSample& e = *at(r, 2.9);  // в 3,0 с начинается обратный переход
            // балансировка независимо: только толкающий, 16 м/с
            FlightCondition fc;
            fc.airspeed = 16;
            for (const auto& id : {"lift_fr", "lift_fl", "lift_rl", "lift_rr"}) fc.rotors[id].enabled = false;
            TrimOptions tro;
            tro.full6 = true;
            const TrimResult tr = trimAircraft(qp, fc, coarse(), tro);
            T::truth("балансировка 16 м/с сошлась", tr.converged);
            T::near("V через 2,9 с полёта самолётом, м/с", e.airspeed, 16.0, 0.2);
            T::near("высота через 2,9 с, м", e.height, to.height0, 0.3);
            T::near("α = α балансировки, °", e.alphaDeg, tr.alphaDeg, 0.2);
            T::rel("обороты толкающего = балансировка", e.rpm.at("pusher"), tr.rpm.at("pusher"), 0.02);
            T::rel("мощность = балансировка", e.electricPower, tr.eval.electricPower, 0.04);
        }

        VT_SECTION("Квадроплан: обратный переход (Q_TRANS_DECEL, Q_BACKTRANS_MS)");
        {
            TransitionOptions to;
            to.ap = qpAp;
            to.profile = "back";
            to.cruiseHoldS = 0.5;
            to.hoverAfterS = 1.0;
            to.tMaxS = 25;
            to.sim.eval = coarse();
            const TransitionResult r = simulateTransition(qp, FlightCondition{}, to);
            std::printf("     обратный переход %.2f с, путь %.1f м, θ max %.1f°\n", r.backDuration, r.backDistance, r.backPitchMax);
            T::truth("обратный переход закончился остановкой", r.backDone);
            // торможение путевой скорости не больше 1,5·Q_TRANS_DECEL (сглаживание по 0,5 с, запас 20 %)
            double decelMax = 0, thetaOver = -1e9;
            const auto& ss = r.sim.samples;
            for (std::size_t i = 0; i < ss.size(); ++i) {
                if (r.phase[i] != TransitionPhase::BackTransition) continue;
                for (std::size_t j = i + 1; j < ss.size(); ++j)
                    if (ss[j].t - ss[i].t >= 0.5 - 1e-9) {
                        const double v0 = std::hypot(ss[i].s.vBody.x, ss[i].s.vBody.z), v1 = std::hypot(ss[j].s.vBody.x, ss[j].s.vBody.z);
                        decelMax = std::max(decelMax, (v0 - v1) / (ss[j].t - ss[i].t));
                        break;
                    }
                // огибающая тангажа: от тангажа самолёта до min(Q_A_ANGLE_MAX, PTCH_LIM_MAX_DEG) за Q_BACKTRANS_MS
                const double f = std::clamp((ss[i].t - r.tBackStart) / 3.0, 0.0, 1.0);
                const double th0 = std::max(at(r, r.tBackStart)->thetaDeg, 0.0);
                const double lim = th0 + f * (std::min(30.0, 20.0) - th0);
                thetaOver = std::max(thetaOver, ss[i].thetaDeg - lim);
            }
            T::within("торможение ≤ 1,5·Q_TRANS_DECEL (3 м/с²) + 20 %", decelMax, 0, 3.6);
            T::within("тангаж не выше огибающей Q_BACKTRANS_MS + 2° (регулятор)", thetaOver, -1e9, 2.0);
        }

        VT_SECTION("Квадроплан: недостижимая AIRSPEED_MIN → находка transition_not_completed (решатель)");
        {
            std::map<std::string, std::string> o{{"profile", "forward"}, {"params", "AIRSPEED_MIN=60,AIRSPEED_CRUISE=62"},
                                                 {"tMax", "4"}, {"hoverHold", "0.5"}, {"nSpanWing", "8"}, {"nSpanOther", "4"},
                                                 {"nChord", "2"}, {"nPsi", "6"}};
            const PointResult pr = T::run("transition", qp, FlightCondition{}, o);
            DesignFinding::Severity sev{};
            T::truth("находка transition_not_completed", T::hasFinding(pr, "transition_not_completed", &sev));
            T::truth("уровень Critical", sev == DesignFinding::Severity::Critical);
            T::near("trans_forward_done = 0", T::scalar(pr, "trans_forward_done"), 0, 0);
            bool phaseLine = false, traj = false;
            for (const auto& l : pr.lines) { phaseLine |= l.name == "ts:phase"; traj |= l.name == "sim_trajectory"; }
            T::truth("линии ts:phase и sim_trajectory", phaseLine && traj);
        }

        VT_SECTION("Квадроплан: находка transition_height_gain (порог из опции)");
        {
            std::map<std::string, std::string> o{{"profile", "back"}, {"params", "AIRSPEED_MIN=13,AIRSPEED_CRUISE=16,Q_TRANSITION_MS=3000"},
                                                 {"cruiseHold", "0.5"}, {"hoverAfter", "0.5"}, {"tMax", "25"},
                                                 {"nSpanWing", "8"}, {"nSpanOther", "4"}, {"nChord", "2"}, {"nPsi", "6"}};
            o["heightGainWarn"] = "0.05";
            const PointResult pr = T::run("transition", qp, FlightCondition{}, o);
            const double gain = T::scalar(pr, "trans_back_height_gain_m");
            std::printf("     набор высоты при обратном переходе %.2f м\n", gain);
            DesignFinding::Severity sev{};
            T::truth("набор > 0,05 м → transition_height_gain", gain > 0.05 && T::hasFinding(pr, "transition_height_gain", &sev));
            T::truth("уровень Warning", sev == DesignFinding::Severity::Warning);
        }

        VT_SECTION("Tilt-tri ред. 7.4, параметры ArduPilot пользователя: переход вперёд");
        const Aircraft tt = T::aircraftFromJson(T::loadJson(T::dataDir() + "/vtol_tilt_tri_rev7.4.vtol.json"));
        {
            TransitionOptions to;
            to.ap = up;
            to.profile = "forward";
            to.hoverHoldS = 1.0;
            to.cruiseHoldS = 0.5;
            to.tMaxS = 12;
            to.sim.eval = coarse();
            const TransitionResult r = simulateTransition(tt, FlightCondition{}, to);
            std::printf("     %s; TIMER %.2f с, DONE %.2f с, путь %.1f м, P max %.0f Вт\n", r.note.c_str(), r.tTimer, r.tDone,
                        r.fwdDistance, r.fwdPowerMax);
            T::truth("переход вперёд завершён", r.forwardDone && r.ok);
            T::truth("классификация: 3 поворотных VTOL+вперёд", r.rotorsTilt.size() == 3 && r.rotorsVtol.size() == 3);
            const SimSample* sT = at(r, r.tTimer);
            T::within("V в начале TIMER: > AIRSPEED_MIN = 19 и не больше чем на шаг", sT->airspeed, 19.0, 19.5);
            // tiltrotor: TIMER кончается, когда наклон дошёл до крейсера: 45° с Q_TILT_RATE_DN 40°/с = 1,125 с
            T::near("TIMER: 45° / 40°/с = 1,125 с", r.tDone - r.tTimer, 1.125, 0.041);
            // наклон в AIRSPEED_WAIT ≤ Q_TILT_MAX от вертикали (задний; передние ± Q_TILT_YAW_ANGLE на рыскание)
            double rearMin = 90, frontMean = 90;
            for (std::size_t i = 0; i < r.sim.samples.size(); ++i)
                if (r.phase[i] == TransitionPhase::AirspeedWait) {
                    const auto& tdeg = r.sim.samples[i].tiltDeg;
                    rearMin = std::min(rearMin, tdeg.at("rear"));
                    frontMean = std::min(frontMean, 0.5 * (tdeg.at("front_l") + tdeg.at("front_r")));
                }
            T::within("AIRSPEED_WAIT: наклон заднего от вертикали ≤ Q_TILT_MAX = 45°", 90 - rearMin, 0, 45.0 + 1e-6);
            T::within("AIRSPEED_WAIT: средний наклон передних ≤ 45° (+1° вектор рыскания)", 90 - frontMean, 0, 46.0);
            T::within("потеря высоты, м", to.height0 - r.fwdHeightMin, -1e9, 2.0);
            std::printf("     обороты на пределе Q_M_SPIN_MAX в переходе вперёд: %.2f с\n", r.fwdRpmSatS);
            // висение под автопилотом против балансировки висения (trim): мощность
            FlightCondition fh;
            for (const auto& rr : tt.rotors) fh.rotors[rr.id].tiltDeg = 90;
            TrimOptions tro;
            tro.full6 = true;
            const TrimResult th = trimAircraft(tt, fh, coarse(), tro);
            const SimSample* sh = at(r, 0.9);
            std::printf("     висение: автопилот %.0f Вт, балансировка %.0f Вт\n", sh->electricPower, th.eval.electricPower);
            T::rel("висение: мощность = балансировка висения (±3 %)", sh->electricPower, th.eval.electricPower, 0.03);
        }

        VT_SECTION("Tilt-tri: таймер Q_TRANSITION_MS истёк раньше наклона — DONE ждёт наклон (quadplane.cpp, TIMER)");
        {
            // ArduPilot (master и 4.x): DONE при «таймер истёк И tilt_angle_achieved()» или при fully_fwd —
            // поэтому с Q_TRANSITION_MS 500 мс и Q_TILT_RATE_DN 10°/с TIMER длится 45°/10°/с = 4,5 с, не 0,5 с
            TransitionOptions to;
            to.ap = up;
            to.ap.transitionMs = 500;
            to.ap.tiltRateDnDegS = 10;
            to.profile = "forward";
            to.hoverHoldS = 0.5;
            to.cruiseHoldS = 0.2;
            to.tMaxS = 14;
            to.sim.eval = coarse();
            const TransitionResult r = simulateTransition(tt, FlightCondition{}, to);
            std::printf("     TIMER %.2f с, DONE %.2f с\n", r.tTimer, r.tDone);
            T::truth("переход вперёд завершён", r.forwardDone);
            // остаток наклона в начале TIMER (в конце AIRSPEED_WAIT газ < 50 % уже вернул часть наклона к висению)
            const double rest = at(r, r.tTimer)->tiltDeg.at("rear");
            std::printf("     наклон заднего в начале TIMER %.2f° (от крейсера)\n", rest);
            T::within("остаток наклона в начале TIMER, ° от крейсера (≥ 90 − Q_TILT_MAX)", rest, 45 - 1e-6, 50);
            T::near("TIMER = остаток / Q_TILT_RATE_DN 10°/с (а не Q_TRANSITION_MS = 0,5 с)", r.tDone - r.tTimer, rest / 10.0, 0.041);
        }

        VT_SECTION("Tilt-tri: обратный переход с крейсера (параметры пользователя)");
        {
            TransitionOptions to;
            to.ap = up;
            to.profile = "back";
            to.cruiseHoldS = 0.5;
            to.hoverAfterS = 0.5;
            to.tMaxS = 30;
            to.sim.eval = coarse();
            const TransitionResult r = simulateTransition(tt, FlightCondition{}, to);
            std::printf("     %s; обратный переход %.1f с, путь %.0f м, высота %.1f…%.1f м, θ max %.1f°, |φ| max %.1f°\n",
                        r.note.c_str(), r.backDuration, r.backDistance, r.backHeightMin, r.backHeightMax, r.backPitchMax, r.rollAbsMax);
            T::truth("обратный переход закончился остановкой без касания земли", r.backDone && r.ok);
            T::within("крен в обратном переходе |φ| ≤ 15°", r.rollAbsMax, 0, 15);
        }
    } catch (const std::exception& e) {
        std::printf("исключение: %s\n", e.what());
        return 1;
    }
    std::printf("\ntest_transition: %d проверок, %d не прошли\n", T::checks(), T::failures());
    return T::failures() == 0 ? 0 : 1;
}
