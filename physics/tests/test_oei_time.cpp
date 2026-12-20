// Отказ мотора по времени (решатель "transition", опции failRotor/failTime; TransitionOptions::failRotor) против
// независимых эталонов.
//  1) Скачок сил в момент отказа: пропала ровно тяга отказавшего ротора — ΔF_z = T (тяга этого ротора до отказа),
//     ΔM_x / ΔF_z = y втулки, ΔM_y / ΔF_z = x_ЦТ − x втулки (связанные оси, плечо от ЦТ; ручной расчёт).
//  2) Висение: исход по времени согласован со статическим ACAI (решатель oei, Du et al. 2015 — независимый метод):
//     ACAI ≤ 0 → потеря управления, находка oei_uncontrollable (Critical); квадроплан X и tilt-tri, задний.
//  3) Самолёт: начальное торможение после отказа толкающего = (T_балансировки + сопротивление остановленного
//     винта) / m — T из балансировки trim (независимый решатель); Q_ASSIST_SPEED возвращает AIRSPEED_WAIT
//     (VTOL_Assist::should_assist, SLT_Transition::update ArduPilot) — моторы VTOL держат высоту.
//     Помощь по углу: гистерезис — ручная трассировка VTOL_Assist::Assist_Hysteresis; ложных включений нет.
//  4) Tilt-tri в крейсере без переднего левого: горизонт держится (как oei_level_feasible_front_l статики).
//  5) Опции решателя: величины oei_*, ошибка failRotor без failTime, неизвестный ротор — предупреждение.
#include <cmath>
#include <cstdio>

#include "support/check.hpp"
#include "support/project_json.hpp"
#include "support/quadplane.hpp"
#include "support/solver_registry.hpp"
#include "vtol/mass.hpp"
#include "vtol/physics/aero_eval.hpp"
#include "vtol/physics/transition.hpp"
#include "vtol/physics/trim.hpp"

using namespace vtol;
using namespace vtol::physics;
namespace T = vtol::test;

namespace {

std::map<std::string, std::string> coarseOpt() {
    return {{"nSpanWing", "8"}, {"nSpanOther", "4"}, {"nChord", "2"}, {"nPsi", "6"}};
}

// последняя выборка до отказа и первая после (обороты отказавшего = 0)
struct Step { const SimSample* before = nullptr; const SimSample* after = nullptr; };
Step failStep(const TransitionResult& r, const std::string& id) {
    Step st;
    for (const auto& s : r.sim.samples) {
        const auto it = s.rpm.find(id);
        const double rpm = it == s.rpm.end() ? 0.0 : it->second;
        if (s.t < r.tFail - 1e-9 && rpm > 0) st.before = &s;
        if (s.t >= r.tFail - 1e-9 && rpm == 0 && !st.after) st.after = &s;
    }
    return st;
}

const SimSample& at(const std::vector<SimSample>& ss, double t) {
    const SimSample* best = &ss.front();
    for (const auto& s : ss)
        if (std::abs(s.t - t) < std::abs(best->t - t)) best = &s;
    return *best;
}

}  // namespace

int main() {
    try {
        const Aircraft qp = T::qp::quadplane();
        ArduTransitionParams qpAp;
        qpAp.airspeedMin = 13;
        qpAp.airspeedCruise = 16;
        qpAp.transitionMs = 3000;
        const Vec3 cg = computeMassProperties(qp, FlightCondition{}).cg;

        VT_SECTION("Квадроплан X, висение: отказ lift_fr — скачок сил = тяга ротора на его плече; ACAI ≤ 0 → потеря управления");
        {
            auto o = coarseOpt();
            const PointResult st = T::run("oei", qp, FlightCondition{}, o);
            const double acaiFr = T::scalar(st, "oei_acai_lift_fr");
            std::printf("     ACAI без отказа %.4f, без lift_fr %.4f\n", T::scalar(st, "oei_acai_nominal"), acaiFr);
            T::truth("статика (oei): без lift_fr ACAI ≤ 0", acaiFr <= 0);

            TransitionOptions to;
            to.ap = qpAp;
            to.profile = "forward";
            to.hoverHoldS = 10;
            to.failRotor = "lift_fr";
            to.failTimeS = 0.5;
            to.tMaxS = 4;
            to.sim.eval = T::qp::coarse();
            to.sim.dt = 0.02;
            to.sim.outputEvery = 1;
            const TransitionResult r = simulateTransition(qp, FlightCondition{}, to);
            std::printf("     %s; отказ %.2f с (%s), крен до %.0f°, потеря высоты %.2f м\n", r.note.c_str(), r.tFail,
                        transitionPhaseName(r.failPhase), r.failRollMax, r.failHeightLoss);
            T::near("время отказа = failTime", r.tFail, 0.5, 0.021);
            T::truth("фаза отказа — висение", r.failPhase == TransitionPhase::Hover);
            T::truth("потеря управления (|φ| > 90° или |θ| > 80°)", r.lostControl);
            T::within("потеря управления меньше чем за 2 с после отказа (расчёт прерван)", r.sim.samples.back().t, 0.5, 2.5);
            const Step s = failStep(r, "lift_fr");
            T::truth("выборки до и после отказа", s.before && s.after);
            // тяга lift_fr до отказа: ротор независимо (BEMT) не пересчитываем — берём из оценки сил той же точки
            FlightCondition fh;
            fh.rotors["pusher"].enabled = false;
            std::map<std::string, double> om;
            for (const auto& [id, rpm] : s.before->rpm) om[id] = rpm * 2 * M_PI / 60;
            const AircraftEval ev = evaluateAircraft(qp, fh, T::qp::coarse(), &om);
            double tFr = 0;
            for (const auto& re : ev.rotors) if (re.id == "lift_fr") tFr = re.result.thrust;
            const Vec3 dF = s.after->forceBody - s.before->forceBody, dM = s.after->momentBody - s.before->momentBody;
            std::printf("     T(lift_fr) %.3f Н; ΔF (%.3f %.3f %.3f) Н, ΔM (%.3f %.3f %.3f) Н·м\n", tFr, dF.x, dF.y, dF.z, dM.x, dM.y, dM.z);
            // связанные оси FRD: тяга вверх = −z, плечо втулки (0,20; 0,45) от ЦТ → y 0,45, x ЦТ − 0,20
            T::rel("ΔF_z = тяга lift_fr до отказа", dF.z, tFr, 0.03);
            T::rel("ΔM_x / ΔF_z = y втулки 0,45 м", dM.x / dF.z, 0.45, 0.05);
            T::rel("ΔM_y / ΔF_z = −(x_ЦТ − x втулки)", dM.y / dF.z, -(cg.x - 0.20), 0.05);
            T::truth("крен на правое крыло, нос вниз (пропал передний правый)", at(r.sim.samples, 1.0).phiDeg > 5 &&
                                                                                    at(r.sim.samples, 1.0).thetaDeg < 0);

            // решатель: находка и величины
            auto so = coarseOpt();
            so["profile"] = "forward";
            so["hoverHold"] = "10";
            so["tMax"] = "4";
            so["failRotor"] = "lift_fr";
            so["failTime"] = "0.5";
            const PointResult pr = T::run("transition", qp, FlightCondition{}, so);
            DesignFinding::Severity sev{};
            T::truth("находка oei_uncontrollable", T::hasFinding(pr, "oei_uncontrollable", &sev));
            T::truth("уровень Critical", sev == DesignFinding::Severity::Critical);
            T::truth("без дубля transition_not_completed", !T::hasFinding(pr, "transition_not_completed"));
            T::near("oei_lost_control = 1", T::scalar(pr, "oei_lost_control"), 1, 0);
            T::near("oei_t_fail_s", T::scalar(pr, "oei_t_fail_s"), 0.5, 0.021);
            T::near("oei_fail_phase = Hover", T::scalar(pr, "oei_fail_phase"), static_cast<double>(TransitionPhase::Hover), 0);
            T::truth("статус Ok (исход — находка, не ошибка расчёта)", pr.status == Status::Ok);
        }

        VT_SECTION("Квадроплан: отказ толкающего в AIRSPEED_WAIT — висение держится, перехода нет");
        {
            TransitionOptions to;
            to.ap = qpAp;
            to.profile = "forward";
            to.hoverHoldS = 0.5;
            to.failRotor = "pusher";
            to.failTimeS = 1.0;
            to.tMaxS = 6;
            to.sim.eval = T::qp::coarse();
            const TransitionResult r = simulateTransition(qp, FlightCondition{}, to);
            std::printf("     отказ %.2f с (%s); V мин %.1f м/с, крен до %.1f°, потеря высоты %.2f м\n", r.tFail,
                        transitionPhaseName(r.failPhase), r.failSpeedMin, r.failRollMax, r.failHeightLoss);
            T::truth("фаза отказа — AIRSPEED_WAIT", r.failPhase == TransitionPhase::AirspeedWait);
            T::truth("управление не потеряно", !r.lostControl && r.ok);
            T::truth("переход не завершён (V < AIRSPEED_MIN без толкающего)", !r.forwardDone);
            T::within("крен после отказа, °", r.failRollMax, 0, 5);
            T::within("потеря высоты после отказа, м", r.failHeightLoss, -1e9, 0.5);
        }

        VT_SECTION("Квадроплан в самолёте: отказ толкающего — торможение = (T + D_остановл.)/m; Q_ASSIST_SPEED");
        {
            // балансировка 16 м/с только толкающим (как в test_transition) — независимо
            FlightCondition fc;
            fc.airspeed = 16;
            for (const auto& id : {"lift_fr", "lift_fl", "lift_rl", "lift_rr"}) fc.rotors[id].enabled = false;
            TrimOptions tro;
            tro.full6 = true;
            const TrimResult tr = trimAircraft(qp, fc, T::qp::coarse(), tro);
            T::truth("балансировка 16 м/с сошлась", tr.converged);
            double tPush = 0;
            for (const auto& re : tr.eval.rotors) if (re.id == "pusher") tPush = re.result.thrust;
            // сопротивление остановленного винта — оценка той же точки (α, рули) с выключенным толкающим
            FlightCondition fs = fc;
            fs.alphaDeg = tr.alphaDeg;
            fs.controlsDeg = tr.controlsDeg;
            fs.rotors["pusher"].enabled = false;
            const AircraftEval es = evaluateAircraft(qp, fs, T::qp::coarse());
            const AircraftEval& e0 = tr.eval;
            // пропавшая сила: оси геометрии x назад → связанные x вперёд, ΔF_x тела = −ΔF_x геометрии
            const double dFx = -(es.aero.force.x - e0.aero.force.x);
            std::printf("     T толкающего %.3f Н; ΔF_x тела (по оценке сил) %.3f Н\n", tPush, dFx);

            TransitionOptions to;
            to.ap = qpAp;
            to.ap.assistSpeed = 12;
            to.profile = "back";
            to.cruiseHoldS = 30;
            to.failRotor = "pusher";
            to.failTimeS = 1.0;
            to.tMaxS = 14;
            to.sim.eval = T::qp::coarse();
            to.sim.dt = 0.02;
            to.sim.outputEvery = 1;
            const TransitionResult r = simulateTransition(qp, FlightCondition{}, to);
            const double m = computeMassProperties(qp, FlightCondition{}).mass;
            const Step s = failStep(r, "pusher");
            T::truth("выборки до и после отказа", s.before && s.after);
            const Vec3 dF = s.after->forceBody - s.before->forceBody;
            std::printf("     ΔF тела (%.3f %.3f %.3f) Н; помощь VTOL с %.2f с, %.1f с; V мин %.1f м/с, потеря высоты %.2f м\n", dF.x,
                        dF.y, dF.z, r.tAssist, r.assistS, r.failSpeedMin, r.failHeightLoss);
            T::truth("фаза отказа — самолёт", r.failPhase == TransitionPhase::FixedWing);
            // ось x тела вперёд: пропала тяга (−T) и добавилось сопротивление винта; эталон — балансировка + оценка
            T::rel("ΔF_x тела = −(T_балансировки + D_остановл.) (оценка той же точки)", dF.x, dFx, 0.05);
            T::within("−ΔF_x / T_балансировки: тяга + сопротивление остановленного винта (≤ +30 %)", -dF.x / tPush, 1.0, 1.3);
            // начальное торможение: ΔV за 0,3 с ≈ ΔF_x/m·0,3 (вес и подъёмная почти не меняются за 0,3 с)
            const SimSample& a0 = at(r.sim.samples, r.tFail), &a1 = at(r.sim.samples, r.tFail + 0.3);
            const double decel = (a1.airspeed - a0.airspeed) / (a1.t - a0.t);
            std::printf("     торможение %.3f м/с², ΔF_x/m %.3f м/с²\n", decel, dF.x / m);
            T::rel("торможение первые 0,3 с = ΔF_x / m", decel, dF.x / m, 0.15);
            T::truth("Q_ASSIST_SPEED 12: моторы VTOL включились при V < 12 м/с", std::isfinite(r.tAssist) &&
                                                                               at(r.sim.samples, r.tAssist).airspeed < 12.05);
            T::truth("управление не потеряно", !r.lostControl && r.ok);
            // после помощи: AIRSPEED_WAIT держит высоту h0 (вертикальный канал VTOL)
            const SimSample& e = r.sim.samples.back();
            std::printf("     в конце: V %.1f м/с, высота %.2f м, фаза %s\n", e.airspeed, e.height, transitionPhaseName(r.phase.back()));
            T::truth("в конце — AIRSPEED_WAIT (помощь)", r.phase.back() == TransitionPhase::AirspeedWait);
            T::within("через ≥ 3 с помощи высота у h0 (±1,5 м)", e.height - to.height0, -1.5, 1.5);
        }

        VT_SECTION("Гистерезис помощи по углу = VTOL_Assist::Assist_Hysteresis (Q_ASSIST_DELAY, снятие 2×)");
        {
            // ручная трассировка кода ArduPilot (VTOL_Assist.cpp, update): шаг 0,1 с, задержка 0,5 с, снятие 1,0 с
            AssistHysteresis h;
            const double d = 0.5, c = 1.0;
            int onAt = -1;
            for (int i = 0; i <= 5; ++i) if (h.update(true, 0.1 * i, d, c)) onAt = i;
            T::truth("0…0,5 с с условием: ещё не включена (нужно строго > задержки)", !h.active && onAt < 0);
            T::truth("0,6 с: включена, update вернул true", h.update(true, 0.6, d, c) && h.active);
            T::truth("повторный вызов с условием — true не повторяется", !h.update(true, 0.7, d, c) && h.active);
            T::truth("условие пропало на 1,0 с (до 1,7 с): ещё активна", !h.update(false, 1.2, d, c) && !h.update(false, 1.7, d, c) && h.active);
            h.update(false, 1.71, d, c);
            T::truth("1,71 с (> 1,0 с без условия): снята", !h.active);
            AssistHysteresis g;
            g.update(true, 0.0, d, c);
            g.update(true, 0.3, d, c);
            g.update(false, 0.4, d, c);  // неактивна + нет условия → сброс начала
            g.update(true, 0.5, d, c);
            T::truth("короткое условие с перерывом: отсчёт задержки заново (0,9 с — нет, 1,01 с — да)",
                     !g.update(true, 0.9, d, c) && g.update(true, 1.01, d, c));
        }

        VT_SECTION("Помощь по углу в полёте: Q_ASSIST_ANGLE из .param, ложных включений нет");
        {
            const ArduTransitionParams up = arduTransitionParams(parseArduParamFile(T::readFile(T::dataDir() + "/params/VTOL_rev7_ArduPilot.param")));
            T::near("Q_ASSIST_ANGLE по умолчанию ArduPilot (в файле нет) = 30°", up.assistAngleDeg, 30, 0);
            T::near("Q_ASSIST_DELAY по умолчанию = 0,5 с", up.assistDelayS, 0.5, 0);
            const ArduTransitionParams q = arduTransitionParams(parseArduParamFile("Q_ASSIST_ANGLE,15\nQ_ASSIST_DELAY,1.5\n"));
            T::truth("Q_ASSIST_ANGLE и Q_ASSIST_DELAY читаются", q.assistAngleDeg == 15 && q.assistDelayS == 1.5);
        }

        VT_SECTION("Tilt-tri ред. 7.4 (параметры пользователя): висение, отказ заднего — ACAI ≤ 0 → потеря управления");
        const Aircraft tt = T::aircraftFromJson(T::loadJson(T::dataDir() + "/vtol_tilt_tri_rev7.4.vtol.json"));
        const std::string paramFile = T::dataDir() + "/params/VTOL_rev7_ArduPilot.param";
        {
            auto o = coarseOpt();
            o["paramFile"] = paramFile;
            const PointResult st = T::run("oei", tt, FlightCondition{}, o);
            std::printf("     ACAI без заднего %.3f\n", T::scalar(st, "oei_acai_rear"));
            T::truth("статика (oei): без заднего ACAI ≤ 0", T::scalar(st, "oei_acai_rear") <= 0);
            auto so = coarseOpt();
            so["paramFile"] = paramFile;
            so["profile"] = "forward";
            so["hoverHold"] = "10";
            so["tMax"] = "4";
            so["failRotor"] = "rear";
            so["failTime"] = "0.5";
            const PointResult pr = T::run("transition", tt, FlightCondition{}, so);
            std::printf("     крен до %.0f°\n", T::scalar(pr, "oei_fail_roll_max_deg"));
            DesignFinding::Severity sev{};
            T::truth("находка oei_uncontrollable Critical", T::hasFinding(pr, "oei_uncontrollable", &sev) &&
                                                             sev == DesignFinding::Severity::Critical);
            T::near("oei_lost_control = 1", T::scalar(pr, "oei_lost_control"), 1, 0);
        }

        VT_SECTION("Tilt-tri: крейсер 20 м/с, отказ переднего левого — горизонт держится (как статика oei)");
        {
            auto o = coarseOpt();
            o["paramFile"] = paramFile;
            FlightCondition fc;
            fc.airspeed = 20;  // AIRSPEED_CRUISE пользователя
            const PointResult st = T::run("oei", tt, fc, o);
            std::printf("     статика: без front_l P %.0f Вт, крен %.2f°\n", T::scalar(st, "oei_power_W_front_l"), T::scalar(st, "oei_bank_deg_front_l"));
            T::near("статика (oei): горизонт без front_l выполним", T::scalar(st, "oei_level_feasible_front_l"), 1, 0);
            auto so = coarseOpt();
            so["paramFile"] = paramFile;
            so["profile"] = "back";
            so["cruiseHold"] = "30";
            so["tMax"] = "5";
            so["failRotor"] = "front_l";
            so["failTime"] = "1";
            const PointResult pr = T::run("transition", tt, FlightCondition{}, so);
            const double roll = T::scalar(pr, "oei_fail_roll_max_deg"), dh = T::scalar(pr, "oei_fail_height_loss_m");
            std::printf("     крен до %.1f°, потеря высоты %.2f м, V мин %.1f м/с\n", roll, dh, T::scalar(pr, "oei_fail_airspeed_min_mps"));
            T::near("oei_lost_control = 0", T::scalar(pr, "oei_lost_control"), 0, 0);
            T::truth("нет oei_uncontrollable", !T::hasFinding(pr, "oei_uncontrollable"));
            T::within("крен после отказа, °", roll, 0, 10);
            T::within("потеря высоты, м", dh, -1e9, 1.0);
            T::within("V не ниже Q_ASSIST_SPEED 16 (помощь не нужна)", T::scalar(pr, "oei_fail_airspeed_min_mps"), 16, 1e9);
            T::truth("помощь не включалась (крен < ROLL_LIMIT_DEG 35 + 5°, Q_ASSIST_ANGLE 30° по умолчанию)",
                     !pr.scalars.count("trans_t_assist_s"));
        }

        VT_SECTION("Опции решателя: failRotor без failTime — ошибка; неизвестный ротор — предупреждение");
        {
            auto so = coarseOpt();
            so["profile"] = "forward";
            so["tMax"] = "0.5";
            so["hoverHold"] = "10";
            so["failRotor"] = "lift_fr";
            const PointResult pe = T::run("transition", qp, FlightCondition{}, so);
            T::truth("failRotor без failTime → статус Error", pe.status == Status::Error);
            so["failRotor"] = "нет_такого";
            so["failTime"] = "0.1";
            const PointResult pw = T::run("transition", qp, FlightCondition{}, so);
            bool warned = false;
            for (const auto& m : pw.messages) warned |= m.level == Message::Level::Warning && m.text.find("нет_такого") != std::string::npos;
            T::truth("неизвестный ротор → предупреждение, расчёт без отказа", warned && pw.status == Status::Ok &&
                                                                               !pw.scalars.count("oei_t_fail_s"));
        }
    } catch (const std::exception& e) {
        std::printf("исключение: %s\n", e.what());
        return 1;
    }
    std::printf("\ntest_oei_time: %d проверок, %d не прошли\n", T::checks(), T::failures());
    return T::failures() == 0 ? 0 : 1;
}
