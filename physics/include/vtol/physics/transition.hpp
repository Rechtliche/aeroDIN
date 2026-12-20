// vtol/physics/transition.hpp — переход висение ↔ крейсер по времени: движение 6DOF (sim6dof.hpp) под управлением
// модели автопилота с логикой ArduPilot QuadPlane 4.7 (SLT_Transition, Tiltrotor; Q_-параметры из .param).
//
// Что повторено из ArduPilot (исходники ArduPlane/quadplane.cpp, tiltrotor.cpp):
//  - фазы перехода вперёд AIRSPEED_WAIT → TIMER → DONE: в AIRSPEED_WAIT роторы VTOL держат высоту, наклон
//    поворотных роторов ограничен Q_TILT_MAX (доля по газу: settilt = clamp((газ − THR_MIN)·0.02, 0, 1)),
//    тангаж ограничен ±Q_TRAN_PIT_MAX (0 при путевой скорости < 3 м/с); TIMER — при воздушной скорости
//    > AIRSPEED_MIN и выше Q_ASSIST_SPEED: поворот полностью вперёд со скоростью Q_TILT_RATE_DN, газ VTOL линейно
//    спадает за Q_TRANSITION_MS (500…30000 мс), у «все роторы поворотные» — смешение с газом самолёта по углу
//    наклона, тангаж ±(Q_TRAN_PIT_MAX+1)·2; DONE — у tiltrotor сразу, как наклон дошёл до крейсерского
//    (fully_fwd), без поворотных роторов — по истечении таймера; Q_TRANS_FAIL (с) — отказ по времени AIRSPEED_WAIT;
//  - обратный переход (вход в Q-режим с позиционным управлением, как QRTL/QLAND): газ самолёта 0, наклон в висение
//    со скоростью Q_TILT_RATE_UP (в ArduPilot UP — к висению, DN — к крейсеру; DN = 0 — как UP),
//    торможение с Q_TRANS_DECEL (ускорение не больше 1.5·Q_TRANS_DECEL),
//    тангаж вверх в огибающей Q_BACKTRANS_MS (от тангажа самолёта до min(Q_A_ANGLE_MAX, PTCH_LIM_MAX_DEG)),
//    роторы VTOL держат высоту;
//  - микшер роторов с постоянными коэффициентами (геометрия висения) и tilt_compensate: в Q-режиме неповоротные
//    ×cos наклона, в переходе поворотные ×1/cos (не более 1/cos 88,2°), доля current_tilt — в среднюю тягу,
//    при насыщении все пропорционально;
//  - вектор рыскания Q_TILT_TYPE 2: дифференциальный наклон боковых поворотных роторов до ±Q_TILT_YAW_ANGLE
//    (×cos наклона; выключен при наклоне больше Q_TILT_MAX);
//  - обороты не выше Q_M_SPIN_MAX (доля хода оборотов по напряжению) и предела привода под нагрузкой.
//  - помощь VTOL (VTOL_Assist::should_assist, ArduPlane/VTOL_Assist.cpp master): по скорости V < Q_ASSIST_SPEED —
//    сразу, без задержки и гистерезиса (как в коде); по углу — аппарат вне огибающей (|φ| > ROLL_LIMIT_DEG + 5° или
//    θ вне PTCH_LIM_MIN/MAX ± 5°) и ошибка крена или тангажа регулятора ≥ Q_ASSIST_ANGLE дольше Q_ASSIST_DELAY,
//    снятие — через 2·Q_ASSIST_DELAY без условия; обе — только при Q_ASSIST_SPEED > 0. Помощь в самолёте и TIMER
//    возвращает AIRSPEED_WAIT (SLT_Transition::update): роторы VTOL держат высоту, тангаж ±Q_TRAN_PIT_MAX
//    (set_FW_roll_pitch, режимы с автогазом), TIMER — когда V > AIRSPEED_MIN и помощь снята. Q_ASSIST_ALT нет;
//  - отказ мотора (TransitionOptions::failRotor/failTimeS): ротор останавливается, автопилот этого не знает.
//
// Что упрощено (это модель автопилота, а не его код; физика аппарата — полная, как в sim6dof):
//  - регуляторы: ПИД ориентации (угол → скорость → угловое ускорение × тензор инерции), высота и скорость —
//    ПИ; TECS заменён раздельными контурами (высота тангажом, скорость газом);
//  - рули — по производным dM/dδ из VLM на AIRSPEED_CRUISE, масштаб по скоростному напору (не ниже ¼ крейсерского,
//    как ограничение speed_scaler); в VTOL-фазах рули и роторы получают один требуемый момент параллельно (как
//    регуляторы самолёта и мультикоптера ArduPilot); микшер роторов — взвешенный МНК с приоритетом
//    крен/тангаж > тяга > рыскание; тяга ротора ∝ (об/мин)² по статике BEMT;
//  - датчики идеальные (воздушная скорость, ориентация, высота), задержек сервоприводов и моторов нет.
#pragma once
#include <limits>
#include <map>
#include <string>
#include <vector>

#include "vtol/physics/sim6dof.hpp"
#include "vtol/solver.hpp"

namespace vtol::physics {

// Параметры ArduPilot, влияющие на переход. По умолчанию — значения ArduPilot 4.7 (кроме AIRSPEED_*: у самолёта
// по умолчанию 9 и 12 м/с — для чужого аппарата их надо задать).
struct ArduTransitionParams {
    double tiltMaxDeg = 45;        // Q_TILT_MAX — наклон от вертикали до достижения AIRSPEED_MIN, °
    double tiltRateUpDegS = 40;    // Q_TILT_RATE_UP, °/с (к висению)
    double tiltRateDnDegS = 0;     // Q_TILT_RATE_DN, °/с (к крейсеру); 0 — как UP
    int tiltType = 0;              // Q_TILT_TYPE: 0 непрерывный, 1 двоичный, 2 вектор рыскания, 3 bicopter
    double tiltYawAngleDeg = 0;    // Q_TILT_YAW_ANGLE, ° (для Q_TILT_TYPE 2)
    double transitionMs = 5000;    // Q_TRANSITION_MS
    double backtransMs = 3000;     // Q_BACKTRANS_MS
    double transDecel = 2.0;       // Q_TRANS_DECEL, м/с²
    double transFailS = 0;         // Q_TRANS_FAIL, с (0 — нет)
    double assistSpeed = 0;        // Q_ASSIST_SPEED, м/с (0 — помощь выключена)
    double assistAngleDeg = 30;    // Q_ASSIST_ANGLE, ° (0 — по углу выключена; работает только при Q_ASSIST_SPEED > 0)
    double assistDelayS = 0.5;     // Q_ASSIST_DELAY, с (задержка включения помощи по углу и высоте; снятие — 2×)
    double tranPitMaxDeg = 3;      // Q_TRAN_PIT_MAX, °
    double angleMaxDeg = 30;       // Q_A_ANGLE_MAX / 100, °
    double airspeedMin = 9;        // AIRSPEED_MIN, м/с
    double airspeedCruise = 12;    // AIRSPEED_CRUISE, м/с
    double pitchMaxDeg = 20;       // PTCH_LIM_MAX_DEG
    double pitchMinDeg = -25;      // PTCH_LIM_MIN_DEG
    double rollMaxDeg = 45;        // ROLL_LIMIT_DEG
    double thrMinPct = 0;          // THR_MIN, %
    double thrMaxPct = 100;        // THR_MAX, %
    double spinMin = 0.15;         // Q_M_SPIN_MIN — нижний предел газа VTOL (доля хода оборотов)
    double spinMax = 0.95;         // Q_M_SPIN_MAX — верхний предел
    double wpSpdUp = 2.5;          // Q_WP_SPD_UP, м/с — предел подъёма роторами VTOL (позиционное управление)
    double wpSpdDn = 1.5;          // Q_WP_SPD_DN, м/с — предел снижения
};

// Гистерезис помощи VTOL как VTOL_Assist::Assist_Hysteresis (ArduPlane/VTOL_Assist.cpp): включается, когда условие
// держится дольше delayS (строго больше), снимается, когда условия нет дольше clearS; update возвращает true
// в момент включения.
struct AssistHysteresis {
    double startS = -1, lastS = -1;
    bool active = false;
    bool update(bool trigger, double t, double delayS, double clearS);
    void reset() { startS = lastS = -1; active = false; }
};

// Файл параметров ArduPilot (.param Mission Planner «ИМЯ,значение» или QGC «ИМЯ значение» / с табуляцией;
// строки # — комментарии). Имена в верхнем регистре.
std::map<std::string, double> parseArduParamFile(const std::string& text);
// Параметры перехода из словаря: отсутствующие — по умолчанию (старые имена ARSPD_FBW_MIN, TRIM_ARSPD_CM,
// LIM_PITCH_MAX/MIN, LIM_ROLL_CD, Q_ANGLE_MAX тоже понимаются).
ArduTransitionParams arduTransitionParams(const std::map<std::string, double>& p);
// Параметры из опций решателя: paramFile (путь к .param) и params («ИМЯ=значение,…» поверх файла).
// Ошибка чтения файла — std::invalid_argument.
std::map<std::string, double> arduParamsFromOptions(const std::map<std::string, std::string>& o);

enum class TransitionPhase { Hover, AirspeedWait, Timer, FixedWing, BackTransition, HoverAfter };
const char* transitionPhaseName(TransitionPhase p);

struct TransitionOptions {
    ArduTransitionParams ap;
    std::string profile = "both";  // forward — висение → крейсер; back — крейсер → висение; both — туда и обратно
    double hoverHoldS = 1.0;       // висение до команды перехода (forward/both)
    double cruiseHoldS = 4.0;      // полёт самолётом после DONE до обратного перехода (both) или до конца (forward)
    double hoverAfterS = 3.0;      // висение после остановки (back/both)
    double tMaxS = 90;             // предел времени расчёта
    double height0 = 30;           // м над землёй в начале
    double hoverStopSpeed = 0.5;   // м/с: обратный переход закончен, когда путевая скорость ниже
    double massOverride = 0;
    // Отказ мотора по времени: ротор failRotor останавливается в failTimeS (с от начала) в любой фазе.
    // Автопилот об отказе не знает (как ArduPilot без обнаружения отказа мотора) и продолжает распределять тягу.
    // Расчёт прекращается при потере управления: |φ| > 90° или |θ| > 80° после отказа.
    std::string failRotor;
    double failTimeS = -1;
    SimOptions sim;                // dt, eval, ветер, влияние земли (tEnd и altitude0 задаются здесь)
};

struct TransitionResult {
    SimResult sim;
    std::vector<TransitionPhase> phase;     // для каждой выборки sim.samples
    std::vector<double> thrPct;             // газ самолёта, %, по выборкам
    bool ok = false;
    std::string note;
    static constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    // события, с (NaN — не было)
    double tForwardStart = nan, tTimer = nan, tDone = nan, tTransFail = nan, tBackStart = nan, tHoverReached = nan;
    bool forwardDone = false, backDone = false, transFail = false;
    // показатели перехода вперёд (от команды до DONE) и обратного (от команды до остановки);
    // α max — только при V ≥ ½ AIRSPEED_MIN (в висении угол потока не имеет смысла)
    double fwdDistance = nan, fwdHeightMin = nan, fwdHeightMax = nan, fwdAlphaMax = nan, fwdPitchMin = nan,
           fwdPitchMax = nan, fwdPowerMax = nan, fwdEnergyWh = nan, fwdRpmSatS = nan;
    double backDuration = nan, backDistance = nan, backHeightMin = nan, backHeightMax = nan, backAlphaMax = nan,
           backPitchMax = nan, backPowerMax = nan, backEnergyWh = nan, backRpmSatS = nan;
    double rollAbsMax = 0;                  // за весь расчёт, °
    // после отказа мотора (TransitionOptions::failRotor)
    double tFail = nan;                     // с
    TransitionPhase failPhase = TransitionPhase::Hover;
    bool lostControl = false;               // |φ| > 90° или |θ| > 80° после отказа
    double failRollMax = nan, failPitchDev = nan, failHeightLoss = nan, failSpeedMin = nan;  // °, °, м, м/с
    // помощь VTOL-моторов в самолёте (Q_ASSIST_SPEED): первое включение и суммарное время, с
    double tAssist = nan, assistS = 0;
    double tAngleAssist = nan;              // первое включение помощи по углу (Q_ASSIST_ANGLE), с
    double surfaceSatS = 0;                 // время с рулём на упоре, с
    std::vector<std::string> rotorsVtol, rotorsForward, rotorsTilt;  // классификация роторов
};

TransitionResult simulateTransition(const Aircraft& ac, const FlightCondition& base, const TransitionOptions& opt);

// Решатель "transition" (ISolver): переход по времени, линии ts:* (как у sim6dof: точки (t, значение, 0)),
// ts:phase (номер фазы TransitionPhase), sim_trajectory; скаляры trans_*; находки transition_not_completed,
// transition_height_loss, transition_height_gain, transition_motor_saturation.
void registerTransition(SolverRegistry& reg);

}  // namespace vtol::physics
