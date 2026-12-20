// Переход висение ↔ крейсер по времени: модель автопилота ArduPilot QuadPlane поверх sim6dof (transition.hpp).
#include "vtol/physics/transition.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <memory>
#include <sstream>
#include <stdexcept>

#include "vtol/physics/aero_eval.hpp"
#include "vtol/physics/bemt.hpp"
#include "vtol/physics/trim.hpp"
#include "vtol/physics/util.hpp"
#include "vtol/solver.hpp"

#include "contract_init.hpp"

namespace vtol::physics {

// ------------------------------------------------------------------ параметры ArduPilot
std::map<std::string, double> parseArduParamFile(const std::string& text) {
    std::map<std::string, double> p;
    std::stringstream ss(text);
    for (std::string line; std::getline(ss, line);) {
        const auto hash = line.find('#');
        if (hash != std::string::npos) line = line.substr(0, hash);
        for (char& c : line)
            if (c == ',' || c == '\t' || c == '\r') c = ' ';
        std::stringstream ls(line);
        std::string name, val;
        if (!(ls >> name >> val)) continue;
        // QGC: «1 1 ИМЯ значение тип» — имя третьим полем
        std::string a3, a4;
        if (std::isdigit(static_cast<unsigned char>(name[0])) && (ls >> a3 >> a4)) {
            name = a3;
            val = a4;
        }
        for (char& c : name) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
        try {
            std::size_t used = 0;
            const double v = std::stod(val, &used);
            if (used == val.size() && std::isfinite(v)) p[name] = v;
        } catch (...) {
        }
    }
    return p;
}

ArduTransitionParams arduTransitionParams(const std::map<std::string, double>& p) {
    ArduTransitionParams a;
    auto get = [&](const char* k, double& dst, double scale = 1.0) {
        auto it = p.find(k);
        if (it != p.end()) dst = it->second * scale;
    };
    get("Q_TILT_MAX", a.tiltMaxDeg);
    get("Q_TILT_RATE_UP", a.tiltRateUpDegS);
    get("Q_TILT_RATE_DN", a.tiltRateDnDegS);
    {
        double t = a.tiltType;
        get("Q_TILT_TYPE", t);
        a.tiltType = static_cast<int>(std::lround(t));
    }
    get("Q_TILT_YAW_ANGLE", a.tiltYawAngleDeg);
    get("Q_TRANSITION_MS", a.transitionMs);
    get("Q_BACKTRANS_MS", a.backtransMs);
    get("Q_TRANS_DECEL", a.transDecel);
    get("Q_TRANS_FAIL", a.transFailS);
    get("Q_ASSIST_SPEED", a.assistSpeed);
    get("Q_ASSIST_ANGLE", a.assistAngleDeg);
    get("Q_ASSIST_DELAY", a.assistDelayS);
    get("Q_TRAN_PIT_MAX", a.tranPitMaxDeg);
    get("Q_ANGLE_MAX", a.angleMaxDeg, 0.01);
    get("Q_A_ANGLE_MAX", a.angleMaxDeg, 0.01);
    get("ARSPD_FBW_MIN", a.airspeedMin);
    get("AIRSPEED_MIN", a.airspeedMin);
    get("TRIM_ARSPD_CM", a.airspeedCruise, 0.01);
    get("AIRSPEED_CRUISE", a.airspeedCruise);
    get("LIM_PITCH_MAX", a.pitchMaxDeg, 0.01);
    get("PTCH_LIM_MAX_DEG", a.pitchMaxDeg);
    get("LIM_PITCH_MIN", a.pitchMinDeg, 0.01);
    get("PTCH_LIM_MIN_DEG", a.pitchMinDeg);
    get("LIM_ROLL_CD", a.rollMaxDeg, 0.01);
    get("ROLL_LIMIT_DEG", a.rollMaxDeg);
    get("THR_MIN", a.thrMinPct);
    get("THR_MAX", a.thrMaxPct);
    get("Q_M_SPIN_MIN", a.spinMin);
    get("Q_M_SPIN_MAX", a.spinMax);
    get("Q_WP_SPD_UP", a.wpSpdUp);
    get("Q_WP_SPD_DN", a.wpSpdDn);
    return a;
}

std::map<std::string, double> arduParamsFromOptions(const std::map<std::string, std::string>& o) {
    std::map<std::string, double> params;
    const std::string pf = optStr(o, "paramFile", "");
    if (!pf.empty()) {
        std::FILE* f = std::fopen(pf.c_str(), "rb");
        if (!f) throw std::invalid_argument("paramFile: не открыть «" + pf + "»");
        std::string text;
        char buf[4096];
        for (std::size_t n; (n = std::fread(buf, 1, sizeof buf, f)) > 0;) text.append(buf, n);
        std::fclose(f);
        params = parseArduParamFile(text);
    }
    std::stringstream ss(optStr(o, "params", ""));
    for (std::string kv; std::getline(ss, kv, ',');) {
        const auto eq = kv.find('=');
        if (eq == std::string::npos) continue;
        std::string k = kv.substr(0, eq), v = kv.substr(eq + 1);
        k.erase(0, k.find_first_not_of(" \t"));
        k.erase(k.find_last_not_of(" \t") + 1);
        for (char& c : k) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
        params[k] = std::stod(v);
    }
    return params;
}

const char* transitionPhaseName(TransitionPhase p) {
    switch (p) {
        case TransitionPhase::Hover: return "висение";
        case TransitionPhase::AirspeedWait: return "AIRSPEED_WAIT";
        case TransitionPhase::Timer: return "TIMER";
        case TransitionPhase::FixedWing: return "самолёт";
        case TransitionPhase::BackTransition: return "обратный переход";
        case TransitionPhase::HoverAfter: return "висение после";
    }
    return "";
}

bool AssistHysteresis::update(bool trigger, double t, double delayS, double clearS) {
    bool ret = false;
    if (trigger) {
        lastS = t;
        if (startS < 0) startS = t;
        if (t - startS > delayS) {
            ret = !active;
            active = true;
        }
    } else if (active) {
        if (lastS < 0 || t - lastS > clearS) reset();
    } else {
        reset();
    }
    return ret;
}

namespace {
constexpr double kG = 9.80665;

Vec3 g2b(const Vec3& v) { return {-v.x, v.y, -v.z}; }  // оси геометрии → связанные (поворот 180° вокруг y)

double wrapPi(double a) {
    while (a > kPi) a -= 2 * kPi;
    while (a < -kPi) a += 2 * kPi;
    return a;
}

Mat3 dcmOf(const std::array<double, 4>& q) {
    const double w = q[0], x = q[1], y = q[2], z = q[3];
    return Mat3{{{1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)},
                 {2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)},
                 {2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)}}};
}
Vec3 mulM(const Mat3& A, const Vec3& v) {
    return {A[0][0] * v.x + A[0][1] * v.y + A[0][2] * v.z, A[1][0] * v.x + A[1][1] * v.y + A[1][2] * v.z,
            A[2][0] * v.x + A[2][1] * v.y + A[2][2] * v.z};
}
Vec3 mulMT(const Mat3& A, const Vec3& v) {
    return {A[0][0] * v.x + A[1][0] * v.y + A[2][0] * v.z, A[0][1] * v.x + A[1][1] * v.y + A[2][1] * v.z,
            A[0][2] * v.x + A[1][2] * v.y + A[2][2] * v.z};
}

// Взвешенный МНК с ограничениями-коробкой: min Σ ρ_r (A_r x − b_r)² + Σ w_i (x_i − p_i)², lo ≤ x ≤ hi.
// Активные ограничения — фиксацией на границе и повторным решением (до n раз).
std::vector<double> boxLsq(const std::vector<std::vector<double>>& A, const std::vector<double>& b,
                           const std::vector<double>& rho, const std::vector<double>& w, const std::vector<double>& p,
                           const std::vector<double>& lo, const std::vector<double>& hi) {
    const std::size_t m = A.size(), n = w.size();
    std::vector<double> x = p;
    std::vector<int> fixed(n, 0);
    for (std::size_t i = 0; i < n; ++i) x[i] = std::clamp(p[i], lo[i], hi[i]);
    for (std::size_t pass = 0; pass <= n; ++pass) {
        std::vector<std::size_t> fr;
        for (std::size_t i = 0; i < n; ++i)
            if (!fixed[i]) fr.push_back(i);
        if (fr.empty()) break;
        const std::size_t k = fr.size();
        std::vector<std::vector<double>> N(k, std::vector<double>(k, 0.0));
        std::vector<double> r(k, 0.0);
        for (std::size_t a = 0; a < k; ++a) {
            N[a][a] += w[fr[a]];
            r[a] += w[fr[a]] * p[fr[a]];
        }
        for (std::size_t row = 0; row < m; ++row) {
            double bb = b[row];
            for (std::size_t i = 0; i < n; ++i)
                if (fixed[i]) bb -= A[row][i] * x[i];
            for (std::size_t a = 0; a < k; ++a) {
                const double ra = rho[row] * A[row][fr[a]];
                r[a] += ra * bb;
                for (std::size_t c = 0; c < k; ++c) N[a][c] += ra * A[row][fr[c]];
            }
        }
        if (!solveSmall(N, r)) break;
        bool viol = false;
        for (std::size_t a = 0; a < k; ++a) x[fr[a]] = r[a];
        for (std::size_t a = 0; a < k; ++a) {
            const std::size_t i = fr[a];
            if (x[i] < lo[i] - 1e-12) { x[i] = lo[i]; fixed[i] = 1; viol = true; }
            else if (x[i] > hi[i] + 1e-12) { x[i] = hi[i]; fixed[i] = 1; viol = true; }
        }
        if (!viol) break;
    }
    for (std::size_t i = 0; i < n; ++i) x[i] = std::clamp(x[i], lo[i], hi[i]);
    return x;
}

struct RotorInfo {
    const Rotor* r = nullptr;
    bool tiltable = false, vtol = false, forward = false;
    double tiltHover = 0, tiltCruise = 0, tiltFixed = 0;
    double kT = 0, kmu = 0;          // T = kT·ω² (статика), Q = kmu·T
    double wLim = 0, wMin = 0;       // рад/с: Q_M_SPIN_MAX и Q_M_SPIN_MIN от предела оборотов
    double tMax = 0;                 // Н: kT·wLim²
    double sgn = 1;                  // spin
};

struct ControlInfo {
    std::string key;
    double lo = -20, hi = 20;
    Vec3 dMdDeg;                     // Н·м/град при qRef, связанные оси
};

// Автопилот: вызывается на каждом шаге sim6dof (входы держатся на шаге).
struct Autopilot {
    // постоянные
    const Aircraft* ac = nullptr;
    TransitionOptions opt;
    double m = 0;
    Mat3 Ib{};                       // связанные оси
    Vec3 cg;
    std::vector<RotorInfo> rotors;
    std::vector<ControlInfo> controls;
    double qRef = 1;
    std::map<std::string, double> ctlTrim;   // рули балансировки крейсера
    double thrCruise = 0.5;                  // газ балансировки крейсера (доля)
    double thetaCruise = 0;                  // тангаж балансировки крейсера, рад
    bool tiltAll = false, hasFwMotor = false, hasVtolMotor = false;
    double arm = 0.5;
    // состояние
    TransitionPhase phase = TransitionPhase::Hover;
    double tOffset = 0, tPrev = -1, tPhase = 0;
    double h0 = 30, psi0 = 0;
    std::map<std::string, double> tilt;      // текущий наклон поворотных роторов (слежение со скоростью)
    std::map<std::string, double> thrust;    // последняя команда тяги, Н
    double apTiltCur = 0;                    // доля 0 (висение) … 1 (вперёд) как current_tilt ArduPilot
    double airspeedReachedTilt = 0;
    double lastVtolThrottle = 0;             // доля ΣTmax VTOL в начале TIMER
    double thr = 0;                          // газ самолёта, доля
    double iThr = 0, iH = 0, iVz = 0;
    Vec3 iRate;                              // интеграторы контура скорости, рад/с²
    double tTimerStart = 0, tBackStart = 0, vBack0 = 0, lastFwPitch = 0;
    double tTransStart = 0;
    bool doneFlag = false;
    // события
    double evForward = TransitionResult::nan, evTimer = TransitionResult::nan, evDone = TransitionResult::nan,
           evFail = TransitionResult::nan, evBack = TransitionResult::nan, evHover = TransitionResult::nan;
    bool finished = false;
    double evRotorFail = TransitionResult::nan, evAssist = TransitionResult::nan, evAngleAssist = TransitionResult::nan;
    // VTOL_Assist::Assist_Hysteresis для помощи по углу; заданные углы прошлого вызова (ошибка регулятора)
    AssistHysteresis angleError;
    double lastPhiC = 0, lastThetaC = 0;
    TransitionPhase failPhase = TransitionPhase::Hover;
    // журнал по вызовам (t, фаза, газ, насыщения)
    struct Log { double t; TransitionPhase ph; double thrPct; bool rpmSat, ctlSat; };
    std::vector<Log> log;
    SimInputs last;                          // выход последнего шага (повтор при dt = 0)
    bool haveLast = false;

    // скорость воздуха в связанных осях
    Vec3 windNED;

    void setTiltTarget(double apTiltTarget, double dt, bool fastTilt) {
        // ArduPilot: доля 0…1 от 90°, к висению — Q_TILT_RATE_UP, к крейсеру — Q_TILT_RATE_DN (0 — как UP)
        const bool up = apTiltTarget < apTiltCur;
        double rate = (up || opt.ap.tiltRateDnDegS <= 0) ? opt.ap.tiltRateUpDegS : opt.ap.tiltRateDnDegS;
        if (fastTilt && !up) rate = std::max(rate, 90.0);
        const double dmax = rate * dt / 90.0;
        apTiltCur = std::clamp(apTiltTarget, apTiltCur - dmax, apTiltCur + dmax);
    }
    bool tiltAchievedForward() const { return apTiltCur >= 1.0 - 1e-9; }

    // наклон ротора по доле ArduPilot (0 — висение, 1 — вперёд): угол от вертикали 90°·доля
    double tiltFor(const RotorInfo& ri, double apTilt) const {
        const double span = ri.tiltCruise - ri.tiltHover;
        const double dir = span >= 0 ? 1.0 : -1.0;
        double t = ri.tiltHover + dir * std::min(90.0 * apTilt, std::abs(span));
        if (apTilt >= 1.0 - 1e-9) t = ri.tiltCruise;
        return t;
    }

    void operator()(const SimState& s, SimInputs& in) {
        const double t = s.t + tOffset;
        const double dt = tPrev < 0 ? 0.0 : t - tPrev;
        if (haveLast && dt <= 1e-12) { in = last; return; }
        tPrev = t;
        const Mat3 R = dcmOf(s.quat);
        const Vec3 eul = eulerFromQuat(s.quat);
        const double phi = eul.x, theta = eul.y, psi = eul.z;
        const Vec3 vAir = s.vBody - mulMT(R, windNED);
        const double V = vAir.norm();
        const Vec3 vNED = mulM(R, s.vBody);
        const double h = opt.sim.altitude0 - s.posNED.z;
        const double climb = -vNED.z;
        const double gs = std::hypot(vNED.x, vNED.y);
        // скорость по курсу ψ0 и поперёк (оси «вперёд по курсу», «вправо»)
        const double vFwd = vNED.x * std::cos(psi) + vNED.y * std::sin(psi);
        const double vLat = -vNED.x * std::sin(psi) + vNED.y * std::cos(psi);
        const auto& ap = opt.ap;

        // ---------------- автомат фаз
        auto enter = [&](TransitionPhase p) { phase = p; tPhase = t; };
        // помощь VTOL (VTOL_Assist::should_assist): по скорости — сразу; по углу — с Q_ASSIST_DELAY и гистерезисом.
        // Считается в режимах самолёта (AIRSPEED_WAIT, TIMER, DONE), только при Q_ASSIST_SPEED > 0.
        bool assist = false;
        {
            const bool fwMode = phase == TransitionPhase::AirspeedWait || phase == TransitionPhase::Timer ||
                                phase == TransitionPhase::FixedWing;
            if (fwMode && ap.assistSpeed > 0) {
                const bool speedAssist = V < ap.assistSpeed;
                bool angleTrig = false;
                if (ap.assistAngleDeg > 0) {
                    const double phD = rad2deg(phi), thD = rad2deg(theta);
                    const bool insideEnv = std::abs(phD) <= ap.rollMaxDeg + 5 && thD < ap.pitchMaxDeg + 5 && thD > ap.pitchMinDeg - 5;
                    const bool insideErr = std::abs(rad2deg(wrapPi(lastPhiC - phi))) < ap.assistAngleDeg &&
                                           std::abs(rad2deg(wrapPi(lastThetaC - theta))) < ap.assistAngleDeg;
                    angleTrig = !insideEnv && !insideErr;
                }
                if (angleError.update(angleTrig, t, ap.assistDelayS, 2 * ap.assistDelayS) && std::isnan(evAngleAssist)) evAngleAssist = t;
                assist = speedAssist || angleError.active;
            } else {
                angleError.reset();
            }
        }
        if ((phase == TransitionPhase::FixedWing || phase == TransitionPhase::Timer) && assist) {
            if (phase == TransitionPhase::FixedWing) {  // моторы VTOL стояли: начинают с тяги висения по весу
                iVz = 0;
                initVtolThrust(0.0);
            }
            enter(TransitionPhase::AirspeedWait);
            if (std::isnan(evAssist)) evAssist = t;
            tTransStart = t;
        }
        switch (phase) {
            case TransitionPhase::Hover:
                if (opt.profile != "back" && t >= opt.hoverHoldS) {
                    enter(TransitionPhase::AirspeedWait);
                    evForward = t;
                    tTransStart = t;
                }
                break;
            case TransitionPhase::AirspeedWait:
                if (ap.transFailS > 0 && t - tTransStart > ap.transFailS && std::isnan(evFail)) evFail = t;
                // SLT_Transition: V > AIRSPEED_MIN и помощь не нужна (ни по скорости, ни по углу)
                if (V > ap.airspeedMin && !assist) {
                    enter(TransitionPhase::Timer);
                    if (std::isnan(evTimer)) evTimer = t;
                    tTimerStart = t;
                    airspeedReachedTilt = apTiltCur;
                    double sumT = 0, sumMax = 0;
                    for (const auto& ri : rotors)
                        if (ri.vtol) { sumT += std::max(thrust[ri.r->id], 0.0); sumMax += ri.tMax; }
                    lastVtolThrottle = sumMax > 0 ? sumT / sumMax : 0;
                }
                break;
            case TransitionPhase::Timer: {
                const double tt = std::clamp(ap.transitionMs, 500.0, 30000.0) / 1000.0;
                // SLT_Transition::update: у tiltrotor полностью вперёд — сразу DONE (таймер не ждётся);
                // без поворотных роторов — по истечении Q_TRANSITION_MS
                const bool tiltDone = rotorsTiltCount() > 0 && tiltAchievedForward();
                if (tiltDone || (rotorsTiltCount() == 0 && t - tTimerStart > tt)) {
                    enter(TransitionPhase::FixedWing);
                    if (std::isnan(evDone)) evDone = t;
                    doneFlag = true;
                    // TECS: минимальный газ = газ роторов вперёд (без провала)
                    iThr = thr - thrCruise;
                }
                break;
            }
            case TransitionPhase::FixedWing:
                if (opt.profile == "both" || opt.profile == "back") {
                    const double t0 = opt.profile == "back" ? 0.0 : evDone;
                    if (t - t0 >= opt.cruiseHoldS) {
                        lastFwPitch = theta;
                        enter(TransitionPhase::BackTransition);
                        evBack = t;
                        tBackStart = t;
                        vBack0 = std::max(vFwd, 0.0);
                        iVz = 0;
                        iH = 0;
                        // роторы VTOL начинают с тяги висения по весу (как spool-up ArduPilot)
                        initVtolThrust(0.0);
                    }
                } else if (t - evDone >= opt.cruiseHoldS) {
                    finished = true;
                }
                break;
            case TransitionPhase::BackTransition:
                if (gs < opt.hoverStopSpeed && t - tBackStart > 0.5) {
                    enter(TransitionPhase::HoverAfter);
                    evHover = t;
                }
                break;
            case TransitionPhase::HoverAfter:
                if (t - evHover >= opt.hoverAfterS) finished = true;
                break;
        }

        const bool vtolActive = phase == TransitionPhase::Hover || phase == TransitionPhase::AirspeedWait ||
                                phase == TransitionPhase::BackTransition || phase == TransitionPhase::HoverAfter;
        const bool fw = phase == TransitionPhase::FixedWing;

        // ---------------- газ самолёта (ПИ по воздушной скорости вокруг газа балансировки)
        {
            const double thrLo = std::max(ap.thrMinPct, 0.0) / 100.0, thrHi = std::clamp(ap.thrMaxPct, 0.0, 100.0) / 100.0;
            if (phase == TransitionPhase::BackTransition || phase == TransitionPhase::HoverAfter ||
                phase == TransitionPhase::Hover) {
                thr = 0;
                iThr = 0;
            } else {
                const double e = ap.airspeedCruise - V;
                const double kp = 0.15;  // газ на м/с недобора скорости (TECS при малой скорости — у предела)
                double u = thrCruise + kp * e + iThr;
                const bool satHi = u >= thrHi && e > 0, satLo = u <= thrLo && e < 0;
                if (phase != TransitionPhase::AirspeedWait && !satHi && !satLo) iThr += 0.03 * e * dt;
                iThr = std::clamp(iThr, -1.0, 1.0);
                thr = std::clamp(thrCruise + kp * e + iThr, thrLo, thrHi);
            }
        }

        // ---------------- наклон поворотных роторов
        {
            double target = 0;
            bool fast = false;
            switch (phase) {
                case TransitionPhase::Hover:
                case TransitionPhase::BackTransition:
                case TransitionPhase::HoverAfter: target = 0; break;  // VTOL-режим без газа вперёд: вертикально
                case TransitionPhase::AirspeedWait: {
                    // settilt = clamp((газ − THR_MIN)·0.02, 0, 1), газ в %
                    const double settilt = std::clamp((thr * 100.0 - std::max(ap.thrMinPct, 0.0)) * 0.02, 0.0, 1.0);
                    target = std::min(settilt * ap.tiltMaxDeg / 90.0, 1.0);
                    break;
                }
                case TransitionPhase::Timer: target = 1.0; break;
                case TransitionPhase::FixedWing: target = 1.0; fast = true; break;
            }
            setTiltTarget(target, dt, fast);
        }

        // ---------------- внешние контуры → заданные углы
        double phiC = 0, thetaC = 0, psiC = psi0;
        const double angMax = deg2rad(ap.angleMaxDeg);
        if (vtolActive) {
            double vFwdTarget = 0;
            if (phase == TransitionPhase::BackTransition)
                vFwdTarget = std::max(vBack0 - ap.transDecel * (t - tBackStart), 0.0);
            if (phase == TransitionPhase::AirspeedWait) {
                // тангаж от TECS (высота), ограничение ±Q_TRAN_PIT_MAX, 0 при путевой скорости < 3 м/с
                const double lim = gs < 3.0 ? 0.0 : deg2rad(ap.tranPitMaxDeg);
                thetaC = std::clamp(0.03 * (h0 - h) - 0.05 * climb, -lim, lim);
            } else {
                const double aLim = phase == TransitionPhase::BackTransition ? 1.5 * ap.transDecel : 0.5 * kG;
                const double aC = std::clamp(0.6 * (vFwdTarget - vFwd), -aLim, aLim);
                thetaC = -std::atan(aC / kG);
                double up = angMax, dn = -angMax;
                if (phase == TransitionPhase::BackTransition && ap.backtransMs > 0) {
                    const double f = std::clamp((t - tBackStart) / (ap.backtransMs / 1000.0), 0.0, 1.0);
                    const double hiLim = std::min(angMax, deg2rad(ap.pitchMaxDeg));
                    up = std::max(lastFwPitch, 0.0) + f * (hiLim - std::max(lastFwPitch, 0.0));
                }
                thetaC = std::clamp(thetaC, dn, up);
            }
            const double aY = std::clamp(-0.6 * vLat, -0.5 * kG, 0.5 * kG);
            phiC = std::clamp(std::atan(aY / kG), -angMax, angMax);
        } else {
            // самолёт и TIMER: тангаж по высоте (вокруг тангажа балансировки), крен по курсу
            const double eh = h0 - h;
            const bool timer = phase == TransitionPhase::Timer;
            const double lim = timer ? deg2rad((ap.tranPitMaxDeg + 1.0) * 2.0) : deg2rad(ap.pitchMaxDeg);
            const double limDn = timer ? -lim : deg2rad(ap.pitchMinDeg);
            double u = thetaCruise + 0.03 * eh - 0.06 * climb + iH;
            if (u < lim && u > limDn) iH += 0.006 * eh * dt;
            iH = std::clamp(iH, -0.2, 0.2);
            thetaC = std::clamp(thetaCruise + 0.03 * eh - 0.06 * climb + iH, limDn, lim);
            phiC = std::clamp(0.8 * wrapPi(psi0 - psi), -deg2rad(std::min(ap.rollMaxDeg, 20.0)), deg2rad(std::min(ap.rollMaxDeg, 20.0)));
        }

        // ---------------- контур ориентации: угол → скорость → угловое ускорение → момент
        Vec3 rateC{4.0 * wrapPi(phiC - phi), 4.0 * wrapPi(thetaC - theta), 2.0 * wrapPi(psiC - psi)};
        if (!vtolActive && V > 3) rateC.z += kG * std::tan(phi) / V;  // согласованный разворот
        const Vec3 eRate = rateC - s.omegaBody;
        const Vec3 kp{8, 8, 4}, ki{4, 4, 1};
        Vec3 acc{kp.x * eRate.x + iRate.x, kp.y * eRate.y + iRate.y, kp.z * eRate.z + iRate.z};
        iRate = iRate + Vec3{ki.x * eRate.x, ki.y * eRate.y, ki.z * eRate.z} * dt;
        iRate = {std::clamp(iRate.x, -3.0, 3.0), std::clamp(iRate.y, -3.0, 3.0), std::clamp(iRate.z, -3.0, 3.0)};
        const Vec3 w = s.omegaBody;
        const Vec3 Mcmd = mulM(Ib, acc) + w.cross(mulM(Ib, w));

        // ---------------- рули: dM/dδ при qRef, масштаб по напору (не ниже ¼ qRef)
        const double rho = opt.sim.eval.bemt.rho > 0 ? opt.sim.eval.bemt.rho : 1.225;
        const double q = 0.5 * rho * V * V;
        const double qSolve = std::max(q, 0.25 * qRef);
        std::map<std::string, double> ctl = ctlTrim;
        bool ctlSat = false;
        if (!controls.empty()) {
            const std::size_t nc = controls.size();
            std::vector<std::vector<double>> A(3, std::vector<double>(nc));
            double sc[3] = {0, 0, 0};
            for (std::size_t j = 0; j < nc; ++j) {
                const Vec3 d = controls[j].dMdDeg * (qSolve / qRef);
                A[0][j] = d.x; A[1][j] = d.y; A[2][j] = d.z;
                sc[0] = std::max(sc[0], std::abs(d.x)); sc[1] = std::max(sc[1], std::abs(d.y)); sc[2] = std::max(sc[2], std::abs(d.z));
            }
            std::vector<double> b{Mcmd.x, Mcmd.y, Mcmd.z};
            std::vector<double> rr(3), ww(nc), pp(nc, 0.0), lo(nc), hi(nc);
            for (int r = 0; r < 3; ++r) rr[r] = sc[r] > 1e-12 ? 1e6 / (sc[r] * sc[r]) : 0.0;
            for (std::size_t j = 0; j < nc; ++j) {
                const auto it = ctlTrim.find(controls[j].key);
                const double d0 = it == ctlTrim.end() ? 0.0 : it->second;
                lo[j] = controls[j].lo - d0;
                hi[j] = controls[j].hi - d0;
                ww[j] = 1.0 / 400.0;
            }
            auto d = boxLsq(A, b, rr, ww, pp, lo, hi);
            // пара «_sym»/«_anti» одного руля: отклонение каждой половины sym ± anti не больше хода руля
            for (std::size_t j = 0; j < nc; ++j) {
                const std::string& kj = controls[j].key;
                if (kj.size() < 4 || kj.compare(kj.size() - 4, 4, "_sym") != 0) continue;
                const std::string name = kj.substr(0, kj.size() - 4);
                for (std::size_t k = 0; k < nc; ++k) {
                    if (controls[k].key != name + "_anti") continue;
                    const double s0 = ctlTrim.count(kj) ? ctlTrim.at(kj) : 0.0, a0 = ctlTrim.count(controls[k].key) ? ctlTrim.at(controls[k].key) : 0.0;
                    const double lim = std::min(std::abs(controls[j].lo), std::abs(controls[j].hi));
                    const double sTot = s0 + d[j], aTot = a0 + d[k];
                    const double worst = std::abs(sTot) + std::abs(aTot);
                    if (worst > lim && worst > 1e-12) {
                        const double f = lim / worst;
                        d[j] = sTot * f - s0;
                        d[k] = aTot * f - a0;
                        ctlSat = true;
                    }
                }
            }
            for (std::size_t j = 0; j < nc; ++j) {
                const auto it = ctlTrim.find(controls[j].key);
                const double d0 = it == ctlTrim.end() ? 0.0 : it->second;
                ctl[controls[j].key] = d0 + d[j];
                if (d[j] <= lo[j] + 1e-9 || d[j] >= hi[j] - 1e-9) ctlSat = true;
            }
        }

        // ---------------- роторы
        in.controlsDeg = ctl;
        lastPhiC = phiC;
        lastThetaC = thetaC;
        bool rpmSat = false;
        const bool timer = phase == TransitionPhase::Timer;
        // наклоны
        for (const auto& ri : rotors)
            if (ri.tiltable) tilt[ri.r->id] = tiltFor(ri, apTiltCur);
        // тяга вверх по оси −Z тела (вертикальный канал), только в VTOL-фазах
        double Fup = 0;
        if (vtolActive) {
            const double hC = phase == TransitionPhase::Hover || phase == TransitionPhase::HoverAfter ||
                                      phase == TransitionPhase::BackTransition || phase == TransitionPhase::AirspeedWait
                                  ? h0
                                  : h;
            const double vzMaxUp = ap.wpSpdUp, vzMaxDn = ap.wpSpdDn;
            const double vzC = std::clamp(1.0 * (hC - h), -vzMaxDn, vzMaxUp);
            const double eVz = vzC - climb;
            iVz = std::clamp(iVz + 1.0 * eVz * dt, -0.5 * kG, 0.5 * kG);
            const double aZ = 2.0 * eVz + iVz;
            Fup = m * (kG + aZ) / std::max(std::cos(phi) * std::cos(theta), 0.5);
        }
        const bool allocRotors = vtolActive || timer;
        // базовая тяга (TIMER): спадающий газ VTOL, смешение с газом самолёта у «все поворотные»
        std::map<std::string, double> base;
        if (timer) {
            const double tt = std::clamp(ap.transitionMs, 500.0, 30000.0) / 1000.0;
            const double scale = std::max((tt - (t - tTimerStart)) / tt, 0.0);
            double thrScaled = std::max(lastVtolThrottle * scale, 0.01);
            if (tiltAll) {
                const double span = 1.0 - airspeedReachedTilt;
                const double ratio = span > 1e-9 ? (std::clamp(apTiltCur, airspeedReachedTilt, 1.0) - airspeedReachedTilt) / span : 1.0;
                thrScaled = std::clamp(thrScaled * (1 - ratio) + thr * ratio, 0.0, 1.0);
            }
            for (const auto& ri : rotors)
                if (ri.vtol) base[ri.r->id] = thrScaled * ri.tMax;
        }
        // ArduPilot: в VTOL-фазах регуляторы мультикоптера и самолёта работают параллельно от одних заданных
        // углов — роторы получают весь требуемый момент, рули тоже (не остаток)
        if (allocRotors) allocate(Fup, Mcmd, timer, base);
        // команды оборотов
        for (const auto& ri : rotors) {
            RotorState st;
            auto itb = in.rotors.find(ri.r->id);
            if (itb != in.rotors.end()) st = itb->second;
            st.thrustN = 0;
            st.tiltDeg = ri.tiltable ? tilt[ri.r->id] : ri.tiltFixed;
            double T = 0;
            bool on = true;
            if (ri.vtol && allocRotors) {
                T = thrust[ri.r->id];
            } else if (ri.forward && !ri.vtol) {
                // мотор только вперёд: газ самолёта (в VTOL-фазах 0, кроме AIRSPEED_WAIT)
                T = thr * ri.tMax;
                on = thr > 1e-6;
            } else if (ri.vtol && ri.forward && fw) {
                T = thr * ri.tMax;  // поворотный ротор в самолёте: газ самолёта
                thrust[ri.r->id] = T;
            } else if (ri.vtol && fw) {
                on = false;          // подъёмный ротор в самолёте остановлен
                thrust[ri.r->id] = 0;
            } else {
                // прочие (не VTOL и не вперёд): как в исходном условии
                in.rotors[ri.r->id] = st;
                continue;
            }
            double wcmd = T > 0 ? std::sqrt(T / ri.kT) : 0.0;
            if (on && ri.vtol && (vtolActive || timer)) wcmd = std::max(wcmd, ri.wMin);
            if (wcmd >= ri.wLim * (1 - 1e-6)) { wcmd = ri.wLim; if (on) rpmSat = true; }
            st.enabled = on && wcmd > 0;
            if (!opt.failRotor.empty() && opt.failTimeS >= 0 && t >= opt.failTimeS - 1e-9 && ri.r->id == opt.failRotor) {
                st.enabled = false;  // отказ: мотор остановлен, винт с сопротивлением (stoppedRotorCd)
                if (std::isnan(evRotorFail)) { evRotorFail = t; failPhase = phase; }
            }
            st.rpm = st.enabled ? wcmd * 60 / (2 * kPi) : 0;
            in.rotors[ri.r->id] = st;
            in.tiltRateDegS[ri.r->id] = 0;
            in.rpmRate[ri.r->id] = 0;
        }
        log.push_back({t, phase, thr * 100, rpmSat, ctlSat});
        last = in;
        haveLast = true;
    }

    int rotorsTiltCount() const {
        int n = 0;
        for (const auto& ri : rotors) n += ri.tiltable && ri.vtol ? 1 : 0;
        return n;
    }

    void initVtolThrust(double extra) {
        double sumMax = 0;
        for (const auto& ri : rotors) if (ri.vtol) sumMax += ri.tMax;
        for (const auto& ri : rotors)
            if (ri.vtol) thrust[ri.r->id] = (m * kG + extra) * ri.tMax / std::max(sumMax, 1e-9);
    }

    // Распределение по роторам VTOL как в ArduPilot: микшер с постоянными коэффициентами (геометрия висения),
    // затем tilt_compensate: в Q-режиме неповоротные ×cos(наклона), в переходе поворотные ×1/cos (не более
    // 1/cos 88,2°); у поворотных роторов доля a = current_tilt уходит в среднее (роль крена/тангажа убывает);
    // при насыщении поворотного — все пропорционально. Вектор рыскания (Q_TILT_TYPE 2): дифференциальный наклон
    // ±Q_TILT_YAW_ANGLE с эффективностью ×cos(наклона), выключен при наклоне больше Q_TILT_MAX.
    // Строки МНК: тяга вверх [кроме TIMER: там коллектив задан], Mx, My, Mz, продольная сила наклона (= 0).
    void allocate(double Fup, const Vec3& M, bool timer, const std::map<std::string, double>& base) {
        std::vector<const RotorInfo*> vr;
        for (const auto& ri : rotors) if (ri.vtol) vr.push_back(&ri);
        if (vr.empty()) return;
        const double phiV = deg2rad(90.0 * apTiltCur);  // наклон поворотных от вертикали
        const bool vectored = opt.ap.tiltType == 2 && opt.ap.tiltYawAngleDeg > 0 && 90.0 * apTiltCur <= opt.ap.tiltMaxDeg + 1e-9;
        std::vector<const RotorInfo*> tr;
        // ArduPilot Tiltrotor::vectoring: рыскание наклоном — только левые/правые поворотные (tiltMotorLeft/Right,
        // RearLeft/RearRight); роторы на оси симметрии (tiltMotorRear) получают общий наклон без рыскания
        if (vectored)
            for (const auto* ri : vr)
                if (ri->tiltable && std::abs(rotorPose(*ri->r, ri->tiltHover).hub.y - cg.y) > 0.05 * arm) tr.push_back(ri);
        const std::size_t n = vr.size() + tr.size();
        const double W = m * kG;
        std::vector<std::vector<double>> A(5, std::vector<double>(n, 0.0));
        std::vector<double> lo(n), hi(n), p(n), wv(n, 1.0);
        double sumUpMax = 0;
        for (std::size_t i = 0; i < vr.size(); ++i) {
            const RotorInfo& ri = *vr[i];
            const RotorPose pose = rotorPose(*ri.r, ri.tiltHover);
            const Vec3 nB = g2b(pose.axis), rB = g2b(pose.hub - cg);
            const Vec3 Mc = rB.cross(nB) + nB * (ri.sgn * ri.kmu);
            A[0][i] = -nB.z * ri.tMax / W;
            A[1][i] = Mc.x * ri.tMax / (W * arm);
            A[2][i] = Mc.y * ri.tMax / (W * arm);
            A[3][i] = Mc.z * ri.tMax / (W * arm);
            sumUpMax += std::max(-nB.z, 0.0) * ri.tMax;
            lo[i] = (ri.wMin * ri.wMin * ri.kT) / ri.tMax;
            hi[i] = 1.0;
        }
        for (std::size_t i = 0; i < vr.size(); ++i) {
            const RotorInfo& ri = *vr[i];
            if (timer) {
                auto it = base.find(ri.r->id);
                p[i] = (it == base.end() ? 0.0 : it->second) / ri.tMax;
            } else {
                p[i] = std::max(Fup, 0.0) / std::max(sumUpMax, 1e-9);
            }
        }
        const double ya = opt.ap.tiltYawAngleDeg;
        for (std::size_t k = 0; k < tr.size(); ++k) {
            const RotorInfo& ri = *tr[k];
            const std::size_t j = vr.size() + k;
            const double tl = ri.tiltHover;
            const double h = 0.5;
            const double T0 = std::max(thrust[ri.r->id], 0.0);
            const RotorPose p1 = rotorPose(*ri.r, tl + h), p0 = rotorPose(*ri.r, tl - h);
            auto wr = [&](const RotorPose& ps, Vec3& F, Vec3& Mo) {
                const Vec3 nB = g2b(ps.axis), rB = g2b(ps.hub - cg);
                F = nB * T0;
                Mo = rB.cross(F) + nB * (ri.sgn * ri.kmu * T0);
            };
            Vec3 F1, M1, F0, M0;
            wr(p1, F1, M1);
            wr(p0, F0, M0);
            const double eff = std::cos(phiV);
            const Vec3 dF = (F1 - F0) / (2 * h) * (ya * eff), dM = (M1 - M0) / (2 * h) * (ya * eff);
            A[0][j] = -dF.z / W;
            A[1][j] = dM.x / (W * arm);
            A[2][j] = dM.y / (W * arm);
            A[3][j] = dM.z / (W * arm);
            A[4][j] = dF.x / W;
            const double cur = tilt.at(ri.r->id);
            const double tlo = std::min(ri.r->tiltMinDeg, ri.r->tiltMaxDeg), thi = std::max(ri.r->tiltMinDeg, ri.r->tiltMaxDeg);
            lo[j] = std::max(-1.0, (tlo - cur) / ya);
            hi[j] = std::min(1.0, (thi - cur) / ya);
            if (lo[j] > hi[j]) lo[j] = hi[j] = 0;
            p[j] = 0;
        }
        // TIMER: коллектив задан (газ VTOL спадает), моменты — приращения вокруг него
        double up0 = Fup / W;
        if (timer) {
            up0 = 0;
            for (std::size_t i = 0; i < vr.size(); ++i) up0 += A[0][i] * p[i];
        }
        std::vector<double> b{up0, M.x / (W * arm), M.y / (W * arm), M.z / (W * arm), 0.0};
        // приоритет: крен/тангаж > тяга > рыскание > продольная сила наклона; веса строк ≫ веса переменных (1)
        std::vector<double> rho{1e7, 1e8, 1e8, 1e6, tr.empty() ? 0.0 : 1e5};
        const auto x = boxLsq(A, b, rho, wv, p, lo, hi);
        // tilt_compensate
        std::vector<double> f(vr.size());
        for (std::size_t i = 0; i < vr.size(); ++i) f[i] = x[i];
        if (apTiltCur > 0) {
            const bool vtolMode = phase == TransitionPhase::Hover || phase == TransitionPhase::BackTransition ||
                                  phase == TransitionPhase::HoverAfter;
            const double inv = 1.0 / std::cos(deg2rad(90.0 * std::min(apTiltCur, 0.98)));
            double sumT = 0;
            int nT = 0;
            for (std::size_t i = 0; i < vr.size(); ++i) {
                if (vr[i]->tiltable) {
                    if (!vtolMode) f[i] *= inv;
                    sumT += f[i];
                    ++nT;
                } else if (vtolMode) {
                    f[i] *= std::cos(phiV);
                }
            }
            if (nT > 0) {
                const double avg = sumT / nT;
                double largest = 0;
                for (std::size_t i = 0; i < vr.size(); ++i)
                    if (vr[i]->tiltable) {
                        f[i] = apTiltCur * avg + f[i] * (1 - apTiltCur);
                        largest = std::max(largest, f[i]);
                    }
                if (largest > 1.0)
                    for (double& v : f) v /= largest;
            }
        }
        for (std::size_t i = 0; i < vr.size(); ++i) thrust[vr[i]->r->id] = std::clamp(f[i], 0.0, 1.0) * vr[i]->tMax;
        for (std::size_t k = 0; k < tr.size(); ++k) {
            const RotorInfo& ri = *tr[k];
            tilt[ri.r->id] += x[vr.size() + k] * ya;
        }
    }
};

bool rotorEnabledIn(const FlightCondition& fc, const Rotor& r) {
    auto it = fc.rotors.find(r.id);
    return it == fc.rotors.end() || it->second.enabled;
}

}  // namespace

TransitionResult simulateTransition(const Aircraft& ac, const FlightCondition& base0, const TransitionOptions& opt) {
    TransitionResult res;
    auto ap = std::make_shared<Autopilot>();
    Autopilot& A = *ap;
    A.ac = &ac;
    A.opt = opt;
    A.windNED = opt.sim.windNED;
    A.h0 = opt.height0;
    A.opt.sim.altitude0 = opt.height0;
    FlightCondition base = base0;
    base.airspeed = 0;
    base.alphaDeg = 0;
    base.betaDeg = 0;
    base.omega = {};
    EvalOptions eo = opt.sim.eval;
    eo.rotors = true;
    eo.fields = false;
    eo.refMode = "ref";
    BemtOptions bo = eo.bemt;
    bo.rho = base.atm.rho;
    bo.mu = base.atm.mu;
    bo.a = base.atm.a;
    A.opt.sim.eval.bemt.rho = base.atm.rho;

    // ---------- классификация роторов
    for (const auto& r : ac.rotors) {
        if (!rotorEnabledIn(base, r)) continue;
        RotorInfo ri;
        ri.r = &r;
        ri.sgn = r.spin > 0 ? 1.0 : -1.0;
        const double lo = std::min(r.tiltMinDeg, r.tiltMaxDeg), hi = std::max(r.tiltMinDeg, r.tiltMaxDeg);
        ri.tiltable = hi - lo > 1e-6;
        ri.tiltFixed = ri.tiltable ? lo : std::clamp(rotorTilt(r, base0), lo, hi);
        if (ri.tiltable) {
            double bestUp = -2, bestFwd = 2;
            for (double tl = lo; tl <= hi + 1e-9; tl += 0.25) {
                const Vec3 a = rotorPose(r, tl).axis;
                if (a.z > bestUp + 1e-12) { bestUp = a.z; ri.tiltHover = tl; }
                if (a.x < bestFwd - 1e-12) { bestFwd = a.x; ri.tiltCruise = tl; }
            }
            ri.vtol = bestUp > 0.7;
            ri.forward = bestFwd < -0.7;
            if (!(ri.vtol && ri.forward)) {  // поворотный, но не «висение + крейсер» — держим как есть
                ri.tiltable = false;
                ri.tiltFixed = std::clamp(rotorTilt(r, base0), lo, hi);
                const Vec3 a = rotorPose(r, ri.tiltFixed).axis;
                ri.vtol = a.z > 0.7;
                ri.forward = a.x < -0.7;
            }
        } else {
            const Vec3 a = rotorPose(r, ri.tiltFixed).axis;
            ri.vtol = a.z > 0.7;
            ri.forward = a.x < -0.7;
            ri.tiltHover = ri.tiltCruise = ri.tiltFixed;
        }
        A.rotors.push_back(ri);
    }
    for (const auto& ri : A.rotors) {
        if (ri.tiltable) res.rotorsTilt.push_back(ri.r->id);
        if (ri.vtol) res.rotorsVtol.push_back(ri.r->id);
        if (ri.forward) res.rotorsForward.push_back(ri.r->id);
        if (ri.vtol && !ri.tiltable) A.hasVtolMotor = true;
        if (ri.forward && !ri.tiltable && !ri.vtol) A.hasFwMotor = true;
    }
    A.tiltAll = !res.rotorsTilt.empty() && !A.hasVtolMotor && !A.hasFwMotor;
    if (res.rotorsVtol.empty()) { res.note = "нет роторов с тягой вверх (висение невозможно)"; return res; }
    if (res.rotorsForward.empty()) { res.note = "нет роторов с тягой вперёд (крейсер невозможен)"; return res; }

    // ---------- массы в висении
    FlightCondition hov = base;
    for (const auto& ri : A.rotors) {
        RotorState st;
        auto it = base.rotors.find(ri.r->id);
        if (it != base.rotors.end()) st = it->second;
        st.tiltDeg = ri.tiltable ? ri.tiltHover : ri.tiltFixed;
        st.rpm = 0;
        st.thrustN = 0;
        hov.rotors[ri.r->id] = st;
    }
    MassProperties mp = computeMassProperties(ac, hov);
    if (mp.mass <= 0) {
        if (opt.massOverride <= 0) { res.note = "нет масс: aircraft.masses или massOverride"; return res; }
        mp.mass = opt.massOverride;
        mp.cg = ac.refPoint;
    }
    A.m = mp.mass;
    A.cg = mp.cg;
    {
        const double s[3] = {-1, 1, -1};
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) A.Ib[i][j] = s[i] * s[j] * mp.inertia[i][j];
    }
    if (A.Ib[0][0] <= 0 || A.Ib[1][1] <= 0 || A.Ib[2][2] <= 0) {
        res.note = "моменты инерции не заданы (нужны распределённые массы)";
        return res;
    }

    // ---------- роторы: предел оборотов, kT, kmu
    {
        // предел привода под нагрузкой — из расчёта висения при 60 % предела хода
        FlightCondition f = hov;
        for (auto& ri : A.rotors) {
            const double w0 = rotorOmegaMax(ac, *ri.r, base.atm.a);
            f.rotors[ri.r->id].rpm = 0.6 * w0 * 60 / (2 * kPi);
        }
        Aircraft a2 = ac;
        a2.refPoint = A.cg;
        EvalOptions e2 = eo;
        e2.surfaces = false;
        e2.slipstream = false;
        const AircraftEval ev = evaluateAircraft(a2, f, e2);
        for (auto& ri : A.rotors) {
            double wMax = rotorOmegaMax(ac, *ri.r, base.atm.a);
            for (const auto& re : ev.rotors)
                if (re.id == ri.r->id && re.electricModel && re.electric.omegaMaxUnderLoad > 0)
                    wMax = std::min(wMax, re.electric.omegaMaxUnderLoad);
            ri.wLim = std::clamp(opt.ap.spinMax, 0.05, 1.0) * wMax;
            ri.wMin = std::clamp(opt.ap.spinMin, 0.0, 0.9) * wMax;
            const BladeGeom blade = makeBlade(*ri.r, bo);
            const double tl = ri.tiltable ? ri.tiltHover : ri.tiltFixed;
            const RotorResult rr = rotorLoads(*ri.r, blade, tl, 0.7 * ri.wLim, Vec3{}, A.cg, bo);
            const double w = 0.7 * ri.wLim;
            ri.kT = rr.thrust > 0 ? rr.thrust / (w * w) : 1e-9;
            ri.kmu = rr.thrust > 0 ? rr.torque / rr.thrust : 0;
            ri.tMax = ri.kT * ri.wLim * ri.wLim;
        }
        double armMax = 0;
        for (const auto& ri : A.rotors) {
            const Vec3 d = rotorPose(*ri.r, ri.tiltable ? ri.tiltHover : ri.tiltFixed).hub - A.cg;
            armMax = std::max(armMax, std::hypot(d.x, d.y));
        }
        A.arm = std::max(armMax, 0.05);
    }

    // ---------- крейсер: балансировка (рули, газ, тангаж) и производные рулей
    const double Vc = opt.ap.airspeedCruise;
    FlightCondition cru = base0;
    cru.airspeed = Vc;
    cru.betaDeg = 0;
    cru.omega = {};
    for (const auto& ri : A.rotors) {
        RotorState st;
        auto it = base0.rotors.find(ri.r->id);
        if (it != base0.rotors.end()) st = it->second;
        st.thrustN = 0;
        st.rpm = 0;
        st.tiltDeg = ri.tiltable ? ri.tiltCruise : ri.tiltFixed;
        st.enabled = ri.forward;  // в самолёте работают только роторы с тягой вперёд
        cru.rotors[ri.r->id] = st;
    }
    TrimResult trc;
    {
        TrimOptions to;
        to.full6 = true;
        to.massOverride = opt.massOverride;
        trc = trimAircraft(ac, cru, eo, to);
        if (trc.converged) {
            A.ctlTrim = trc.controlsDeg;
            A.thetaCruise = deg2rad(trc.alphaDeg);
            double s = 0;
            int n = 0;
            for (const auto& ri : A.rotors)
                if (ri.forward) {
                    auto it = trc.rpm.find(ri.r->id);
                    if (it == trc.rpm.end()) continue;
                    const double w = it->second * 2 * kPi / 60;
                    s += (w / ri.wLim) * (w / ri.wLim);
                    ++n;
                }
            if (n > 0) A.thrCruise = std::clamp(s / n, 0.0, 1.0);
        } else {
            res.note = "балансировка крейсера на AIRSPEED_CRUISE не сошлась: прямая связь рулей и газа нулевая";
        }
    }
    {
        // dM/dδ (связанные оси) VLM без роторов на AIRSPEED_CRUISE, α балансировки (или 4°)
        Aircraft a2 = ac;
        a2.refPoint = A.cg;
        FlightCondition f = cru;
        f.alphaDeg = trc.converged ? trc.alphaDeg : 4.0;
        for (auto& [k, st] : f.rotors) st.enabled = false;
        f.controlsDeg = A.ctlTrim;
        EvalOptions e2 = eo;
        e2.rotors = false;
        e2.slipstream = false;
        A.qRef = 0.5 * base.atm.rho * Vc * Vc;
        for (const auto& s : ac.surfaces)
            for (const auto& c : s.controls)
                for (int kind = 0; kind < 2; ++kind) {
                    if ((kind == 0 && c.gainSym == 0) || (kind == 1 && c.gainAnti == 0)) continue;
                    const std::string key = c.name + (kind == 0 ? "_sym" : "_anti");
                    bool dup = false;
                    for (const auto& ci : A.controls) dup |= ci.key == key;
                    if (dup) continue;
                    ControlInfo ci;
                    ci.key = key;
                    ci.lo = c.minDeg;
                    ci.hi = c.maxDeg;
                    const double d0 = A.ctlTrim.count(key) ? A.ctlTrim[key] : 0.0;
                    FlightCondition fp = f, fm = f;
                    fp.controlsDeg[key] = d0 + 2;
                    fm.controlsDeg[key] = d0 - 2;
                    const Vec3 Mp = g2b(evaluateAircraft(a2, fp, e2).aero.moment);
                    const Vec3 Mm = g2b(evaluateAircraft(a2, fm, e2).aero.moment);
                    ci.dMdDeg = (Mp - Mm) / 4.0;
                    if (ci.dMdDeg.norm() > 1e-9) A.controls.push_back(ci);
                }
    }

    // ---------- начальное состояние
    SimState s0;
    SimInputs in0;
    in0.controlsDeg = A.ctlTrim;
    if (opt.profile == "back") {
        if (!trc.converged) { res.note = "профиль back: " + res.note; return res; }
        s0 = stateFromTrim(cru, trc.alphaDeg);
        in0 = inputsFromTrim(cru, trc);
        A.phase = TransitionPhase::FixedWing;
        A.apTiltCur = 1.0;
        A.thr = A.thrCruise;
        A.evDone = 0;
        A.doneFlag = true;
        for (const auto& ri : A.rotors) A.thrust[ri.r->id] = ri.forward ? A.thrCruise * ri.tMax : 0;
    } else {
        A.phase = TransitionPhase::Hover;
        A.apTiltCur = 0.0;
        A.initVtolThrust(0.0);
        in0.rotors = hov.rotors;
    }
    for (const auto& ri : A.rotors) A.tilt[ri.r->id] = A.tiltFor(ri, A.apTiltCur);
    A.psi0 = 0;

    // ---------- движение по отрезкам (контроллер решает, когда закончить)
    SimOptions so = opt.sim;
    so.altitude0 = opt.height0;
    so.eval = eo;
    so.massOverride = opt.massOverride;
    const double chunk = std::max(0.5, 5 * so.dt);
    so.tEnd = chunk;
    SimController ctl = [ap](const SimState& s, SimInputs& in) { (*ap)(s, in); };
    SimState s = s0;
    double tNow = 0;
    bool first = true;
    while (!A.finished && tNow < opt.tMaxS - 1e-9) {
        A.tOffset = tNow;
        SimState sc = s;
        sc.t = 0;
        // высота отрезка: altitude0 − z, z накапливается в posNED (не сбрасываем)
        SimResult r = simulate6dof(ac, base, sc, in0, nullptr, &ctl, so);
        res.sim.evaluations += r.evaluations;
        if (r.samples.empty()) { res.note = r.note; break; }
        for (std::size_t i = first ? 0 : 1; i < r.samples.size(); ++i) {
            SimSample smp = r.samples[i];
            smp.t += tNow;
            smp.s.t += tNow;
            res.sim.samples.push_back(smp);
        }
        first = false;
        if (!r.ok || r.hitGround) {
            res.sim.hitGround = r.hitGround;
            res.note = r.note;
            break;
        }
        s = r.samples.back().s;
        tNow += chunk;
        if (!std::isnan(A.evRotorFail)) {
            const SimSample& l = r.samples.back();
            if (std::abs(l.phiDeg) > 90 || std::abs(l.thetaDeg) > 80) {
                res.lostControl = true;
                res.note = "потеря управления после отказа " + opt.failRotor;
                break;
            }
        }
        in0 = A.last;  // следующий отрезок начинается с последних входов
    }
    res.sim.ok = !res.sim.samples.empty();
    res.ok = res.sim.ok && !res.sim.hitGround;

    // ---------- фазы и газ по выборкам
    for (const auto& smp : res.sim.samples) {
        TransitionPhase ph = TransitionPhase::Hover;
        double tp = 0;
        // последний вызов контроллера не позже времени выборки
        auto it = std::upper_bound(A.log.begin(), A.log.end(), smp.t + 1e-9,
                                   [](double t, const Autopilot::Log& l) { return t < l.t; });
        if (it != A.log.begin()) { --it; ph = it->ph; tp = it->thrPct; }
        res.phase.push_back(ph);
        res.thrPct.push_back(tp);
    }
    res.tForwardStart = A.evForward;
    res.tTimer = A.evTimer;
    res.tDone = opt.profile == "back" ? TransitionResult::nan : A.evDone;
    res.tTransFail = A.evFail;
    res.tBackStart = A.evBack;
    res.tHoverReached = A.evHover;
    res.forwardDone = opt.profile != "back" && !std::isnan(res.tDone);
    res.backDone = !std::isnan(res.tHoverReached);
    res.transFail = !std::isnan(A.evFail);
    res.tAssist = A.evAssist;
    res.tAngleAssist = A.evAngleAssist;
    if (!std::isnan(res.tAssist))
        for (std::size_t i = 1; i < A.log.size(); ++i)
            if (A.log[i - 1].t >= res.tAssist - 1e-9 && A.log[i - 1].ph == TransitionPhase::AirspeedWait) res.assistS += A.log[i].t - A.log[i - 1].t;

    // ---------- показатели
    auto window = [&](double t0, double t1, double& dist, double& hMin, double& hMax, double& aMax, double& thMin,
                      double& thMax, double& pMax, double& eWh, double& satS) {
        dist = hMin = hMax = aMax = thMin = thMax = pMax = eWh = satS = TransitionResult::nan;
        const SimSample* a = nullptr;
        const SimSample* prev = nullptr;
        for (const auto& smp : res.sim.samples) {
            if (smp.t < t0 - 1e-9 || smp.t > t1 + 1e-9) continue;
            if (!a) {
                a = &smp;
                hMin = hMax = smp.height;
                aMax = -1e9;
                thMin = thMax = smp.thetaDeg;
                pMax = smp.electricPower;
                eWh = 0;
                satS = 0;
            }
            hMin = std::min(hMin, smp.height);
            hMax = std::max(hMax, smp.height);
            // α — только когда крыло несёт (V ≥ ½ AIRSPEED_MIN): в висении угол потока не имеет смысла
            if (smp.airspeed >= 0.5 * opt.ap.airspeedMin) aMax = std::isfinite(aMax) && aMax > -1e8 ? std::max(aMax, smp.alphaDeg) : smp.alphaDeg;
            thMin = std::min(thMin, smp.thetaDeg);
            thMax = std::max(thMax, smp.thetaDeg);
            pMax = std::max(pMax, smp.electricPower);
            if (prev) eWh += 0.5 * (prev->electricPower + smp.electricPower) * (smp.t - prev->t) / 3600.0;
            prev = &smp;
            dist = std::hypot(smp.s.posNED.x - a->s.posNED.x, smp.s.posNED.y - a->s.posNED.y);
        }
        for (std::size_t i = 1; i < A.log.size(); ++i)
            if (A.log[i].t >= t0 && A.log[i].t <= t1 && A.log[i].rpmSat) satS += A.log[i].t - A.log[i - 1].t;
        if (!(aMax > -1e8)) aMax = TransitionResult::nan;
    };
    const double tLast = res.sim.samples.empty() ? 0.0 : res.sim.samples.back().t;
    if (!std::isnan(res.tForwardStart)) {
        const double t1 = res.forwardDone ? res.tDone : tLast;
        window(res.tForwardStart, t1, res.fwdDistance, res.fwdHeightMin, res.fwdHeightMax, res.fwdAlphaMax,
               res.fwdPitchMin, res.fwdPitchMax, res.fwdPowerMax, res.fwdEnergyWh, res.fwdRpmSatS);
    }
    if (!std::isnan(res.tBackStart)) {
        const double t1 = res.backDone ? res.tHoverReached : tLast;
        double thMin = 0;
        window(res.tBackStart, t1, res.backDistance, res.backHeightMin, res.backHeightMax, res.backAlphaMax, thMin,
               res.backPitchMax, res.backPowerMax, res.backEnergyWh, res.backRpmSatS);
        res.backDuration = t1 - res.tBackStart;
    }
    for (const auto& smp : res.sim.samples) res.rollAbsMax = std::max(res.rollAbsMax, std::abs(smp.phiDeg));
    if (!opt.failRotor.empty() && opt.failTimeS >= 0 && std::isnan(A.evRotorFail)) {
        bool known = false;
        for (const auto& ri : A.rotors) known |= ri.r->id == opt.failRotor;
        if (!known) res.note = "failRotor: нет работающего ротора «" + opt.failRotor + "»";
    }
    if (!std::isnan(A.evRotorFail)) {
        res.tFail = A.evRotorFail;
        res.failPhase = A.failPhase;
        const SimSample* s0 = nullptr;
        for (const auto& smp : res.sim.samples) {
            if (smp.t < res.tFail - 1e-9) continue;
            if (!s0) {
                s0 = &smp;
                res.failRollMax = 0;
                res.failPitchDev = 0;
                res.failHeightLoss = 0;
                res.failSpeedMin = smp.airspeed;
            }
            res.failRollMax = std::max(res.failRollMax, std::abs(smp.phiDeg));
            res.failPitchDev = std::max(res.failPitchDev, std::abs(smp.thetaDeg - s0->thetaDeg));
            res.failHeightLoss = std::max(res.failHeightLoss, s0->height - smp.height);
            res.failSpeedMin = std::min(res.failSpeedMin, smp.airspeed);
        }
    }
    for (std::size_t i = 1; i < A.log.size(); ++i)
        if (A.log[i].ctlSat && A.log[i].ph != TransitionPhase::Hover && A.log[i].ph != TransitionPhase::HoverAfter)
            res.surfaceSatS += A.log[i].t - A.log[i - 1].t;
    if (res.note.empty() && !trc.converged) res.note = "балансировка крейсера не сошлась";
    return res;
}

// ------------------------------------------------------------------ решатель
namespace {

// число для текста находки: 2 знака после запятой (std::to_string даёт 6)
std::string num(double v, int prec = 2) {
    std::ostringstream os;
    os.setf(std::ios::fixed);
    os.precision(prec);
    os << v;
    return os.str();
}

class TransitionSolver final : public ISolver {
public:
    const SolverInfo& info() const override {
        static const SolverInfo i = makeInfo(
            "transition", "Переход висение ↔ крейсер (ArduPilot)",
            "6DOF (sim6dof) + модель автопилота ArduPilot QuadPlane 4.7: фазы AIRSPEED_WAIT/TIMER/DONE, обратный переход "
            "с Q_TRANS_DECEL и Q_BACKTRANS_MS, наклон Q_TILT_MAX/Q_TILT_RATE, вектор рыскания; силы VLM + BEMT + струи",
            CapTrim | CapRotor | CapSurface3D | CapInteraction | CapViscous | CapUnsteady, "0.1.0",
            std::vector<SolverInfo::Option>{
                makeOption("profile", "Профиль", "both", "forward — висение → крейсер; back — крейсер → висение; both — туда и обратно"),
                makeOption("paramFile", "Файл параметров ArduPilot", "",
                           "путь к .param; пусто — значения по умолчанию ArduPilot 4.7 и опции params"),
                makeOption("params", "Параметры ArduPilot", "",
                           "ИМЯ=значение через запятую поверх файла, например Q_TILT_MAX=45,AIRSPEED_MIN=19"),
                makeOption("height", "Высота над землёй в начале, м", "30", ""),
                makeOption("hoverHold", "Висение до перехода, с", "1", ""),
                makeOption("cruiseHold", "Полёт самолётом после перехода, с", "4", ""),
                makeOption("hoverAfter", "Висение после остановки, с", "3", ""),
                makeOption("tMax", "Предел времени, с", "90", ""),
                makeOption("dt", "Шаг, с", "0.02", "Рунге–Кутта 4; с винтами ~4 расчёта сил на шаг"),
                makeOption("outputEvery", "Вывод каждого n-го шага", "2", ""),
                makeOption("heightLossWarn", "Допустимая потеря высоты, м", "3", "больше — находка transition_height_loss"),
                makeOption("heightGainWarn", "Допустимый набор высоты, м", "5",
                           "больше — находка transition_height_gain («вспухание» при обратном переходе)"),
                makeOption("satWarn", "Допустимое время на пределе оборотов, с", "0.5", "больше — находка transition_motor_saturation"),
                makeOption("windN", "Ветер на север, м/с", "0", "встречный при отрицательном (полёт на север)"),
                makeOption("windE", "Ветер на восток, м/с", "0", ""),
                makeOption("groundEffect", "Влияние земли", "0", ""),
                makeOption("jointQuantDeg", "Шаг углов поворотных узлов, °", "1", ""),
                makeOption("failRotor", "Отказ мотора: ротор", "", "id ротора; пусто — без отказа"),
                makeOption("failTime", "Отказ мотора: время, с", "", "от начала расчёта (в любой фазе)"),
                makeOption("mass", "Масса, кг", "", "если в проекте нет масс"),
                makeOption("nSpanWing", "Панелей по размаху (крыло)", "12", ""),
                makeOption("nChord", "Панелей по хорде", "3", ""),
                makeOption("nPsi", "Точек по азимуту", "8", "")});
        return i;
    }

    PointResult solvePoint(const Aircraft& ac, const FlightCondition& fc, const std::map<std::string, std::string>& o,
                           const ProgressSink& sink) override {
        PointResult pr;
        pr.condition = fc;
        try {
            std::map<std::string, std::string> oo = o;
            if (!oo.count("nSpanWing")) oo["nSpanWing"] = "12";
            if (!oo.count("nSpanOther")) oo["nSpanOther"] = "6";
            if (!oo.count("nChord")) oo["nChord"] = "3";
            if (!oo.count("nPsi")) oo["nPsi"] = "8";
            oo["fields"] = "0";
            TransitionOptions to;
            to.sim.eval = evalOptionsFrom(oo, "trim");
            const std::map<std::string, double> params = arduParamsFromOptions(o);
            to.ap = arduTransitionParams(params);
            to.profile = optStr(o, "profile", "both");
            if (to.profile != "forward" && to.profile != "back" && to.profile != "both")
                throw std::invalid_argument("profile: forward, back или both");
            to.height0 = optNum(o, "height", 30);
            to.hoverHoldS = optNum(o, "hoverHold", 1);
            to.cruiseHoldS = optNum(o, "cruiseHold", 4);
            to.hoverAfterS = optNum(o, "hoverAfter", 3);
            to.tMaxS = optNum(o, "tMax", 90);
            to.massOverride = optNum(o, "mass", 0);
            to.failRotor = optStr(o, "failRotor", "");
            to.failTimeS = optNum(o, "failTime", -1);
            if (!to.failRotor.empty() && to.failTimeS < 0) throw std::invalid_argument("failRotor задан без failTime");
            to.sim.dt = optNum(o, "dt", 0.02);
            to.sim.outputEvery = static_cast<int>(optNum(o, "outputEvery", 2));
            to.sim.windNED = {optNum(o, "windN", 0), optNum(o, "windE", 0), 0};
            to.sim.groundEffect = optNum(o, "groundEffect", 0) != 0;
            to.sim.jointQuantDeg = optNum(o, "jointQuantDeg", 1);
            if (!(to.sim.dt > 0) || !(to.tMaxS > 0)) throw std::invalid_argument("dt и tMax должны быть > 0");
            sink.report(0.02, "подготовка: роторы, балансировка крейсера, производные рулей");
            if (sink.isCancelled()) { pr.status = Status::Cancelled; return pr; }
            const TransitionResult r = simulateTransition(ac, fc, to);
            fill(pr, r, to, optNum(o, "heightLossWarn", 3), optNum(o, "heightGainWarn", 5), optNum(o, "satWarn", 0.5));
        } catch (const std::exception& e) {
            pr.status = Status::Error;
            pr.messages.push_back(makeMessage(Message::Level::Error, std::string("transition: ") + e.what()));
        }
        return pr;
    }

private:
    static void fill(PointResult& pr, const TransitionResult& r, const TransitionOptions& to, double hWarn, double gainWarn, double satWarn) {
        const auto& smp = r.sim.samples;
        pr.scalars["trans_ok"] = r.ok;
        pr.scalars["sim_evaluations"] = r.sim.evaluations;
        if (!r.note.empty()) pr.messages.push_back(makeMessage(Message::Level::Info, "transition: " + r.note));
        if (smp.empty()) {
            pr.status = Status::Error;
            pr.messages.push_back(makeMessage(Message::Level::Error, "transition: нет результата: " + r.note));
            return;
        }
        auto ts = [&](const std::string& name, auto get) {
            Polyline l;
            l.name = "ts:" + name;
            for (std::size_t i = 0; i < smp.size(); ++i) l.points.push_back({smp[i].t, get(i), 0});
            pr.lines.push_back(std::move(l));
        };
        constexpr double r2d = 180.0 / kPi;
        ts("airspeed_mps", [&](std::size_t i) { return smp[i].airspeed; });
        ts("alpha_deg", [&](std::size_t i) { return smp[i].alphaDeg; });
        ts("beta_deg", [&](std::size_t i) { return smp[i].betaDeg; });
        ts("phi_deg", [&](std::size_t i) { return smp[i].phiDeg; });
        ts("theta_deg", [&](std::size_t i) { return smp[i].thetaDeg; });
        ts("psi_deg", [&](std::size_t i) { return smp[i].psiDeg; });
        ts("height_m", [&](std::size_t i) { return smp[i].height; });
        ts("q_dps", [&](std::size_t i) { return smp[i].s.omegaBody.y * r2d; });
        ts("power_W", [&](std::size_t i) { return smp[i].electricPower; });
        ts("phase", [&](std::size_t i) { return static_cast<double>(r.phase[i]); });
        ts("throttle_fw_pct", [&](std::size_t i) { return r.thrPct[i]; });
        for (const auto& [k, v0] : smp.front().rpm) {
            static_cast<void>(v0);
            ts("rpm_" + k, [&, k](std::size_t i) { auto it = smp[i].rpm.find(k); return it == smp[i].rpm.end() ? 0.0 : it->second; });
        }
        for (const auto& id : r.rotorsTilt)
            ts("tilt_" + id + "_deg", [&, id](std::size_t i) { auto it = smp[i].tiltDeg.find(id); return it == smp[i].tiltDeg.end() ? 0.0 : it->second; });
        for (const auto& [k, v0] : smp.front().controlsDeg) {
            static_cast<void>(v0);
            ts("ctl_" + k + "_deg", [&, k](std::size_t i) { auto it = smp[i].controlsDeg.find(k); return it == smp[i].controlsDeg.end() ? 0.0 : it->second; });
        }
        Polyline traj;
        traj.name = "sim_trajectory";
        for (const auto& x : smp) {
            traj.points.push_back({-x.s.posNED.x, x.s.posNED.y, x.height});
            traj.scalar.push_back(x.t);
        }
        pr.lines.push_back(std::move(traj));

        auto put = [&](const std::string& k, double v) { if (std::isfinite(v)) pr.scalars[k] = v; };
        put("trans_t_forward_start_s", r.tForwardStart);
        put("trans_t_timer_s", r.tTimer);
        put("trans_t_done_s", r.tDone);
        put("trans_t_back_start_s", r.tBackStart);
        put("trans_t_hover_s", r.tHoverReached);
        pr.scalars["trans_forward_done"] = r.forwardDone;
        pr.scalars["trans_back_done"] = r.backDone;
        pr.scalars["trans_fail_timeout"] = r.transFail;
        put("trans_t_assist_s", r.tAssist);
        put("trans_t_angle_assist_s", r.tAngleAssist);
        pr.scalars["trans_assist_s"] = r.assistS;
        if (r.forwardDone) {
            put("trans_fwd_duration_s", r.tDone - r.tForwardStart);
            put("trans_fwd_airspeed_wait_s", r.tTimer - r.tForwardStart);
        }
        put("trans_fwd_distance_m", r.fwdDistance);
        put("trans_fwd_height_loss_m", to.height0 - r.fwdHeightMin);
        put("trans_fwd_height_gain_m", r.fwdHeightMax - to.height0);
        put("trans_fwd_alpha_max_deg", r.fwdAlphaMax);
        put("trans_fwd_pitch_min_deg", r.fwdPitchMin);
        put("trans_fwd_pitch_max_deg", r.fwdPitchMax);
        put("trans_fwd_power_max_W", r.fwdPowerMax);
        put("trans_fwd_energy_Wh", r.fwdEnergyWh);
        put("trans_fwd_rpm_limit_s", r.fwdRpmSatS);
        put("trans_back_duration_s", r.backDuration);
        put("trans_back_distance_m", r.backDistance);
        put("trans_back_height_loss_m", to.height0 - r.backHeightMin);
        put("trans_back_height_gain_m", r.backHeightMax - to.height0);
        put("trans_back_alpha_max_deg", r.backAlphaMax);
        put("trans_back_pitch_max_deg", r.backPitchMax);
        put("trans_back_power_max_W", r.backPowerMax);
        put("trans_back_energy_Wh", r.backEnergyWh);
        put("trans_back_rpm_limit_s", r.backRpmSatS);
        pr.scalars["trans_roll_absmax_deg"] = r.rollAbsMax;
        pr.scalars["trans_surface_limit_s"] = r.surfaceSatS;
        {
            std::string cls = "VTOL:";
            for (const auto& id : r.rotorsVtol) cls += " " + id;
            cls += "; вперёд:";
            for (const auto& id : r.rotorsForward) cls += " " + id;
            cls += "; поворотные:";
            for (const auto& id : r.rotorsTilt) cls += " " + id;
            pr.messages.push_back(makeMessage(Message::Level::Info, "transition: роторы — " + cls));
        }

        // находки
        using S = DesignFinding::Severity;
        // при отказе мотора исход описывает находка oei_* ниже, «переход не завершён» не дублируется
        const bool failed = !std::isnan(r.tFail);
        const bool wantFwd = to.profile != "back" && !failed, wantBack = to.profile != "forward" && !failed;
        if (r.sim.hitGround && !failed)
            pr.findings.push_back(makeFinding(S::Critical, "transition_not_completed", "transition",
                                              "Аппарат коснулся земли во время перехода", "", to.height0, 0, "м",
                                              "Увеличьте высоту перехода, запас тяги VTOL или Q_TRANSITION_MS"));
        if (wantFwd && !r.forwardDone && !r.sim.hitGround)
            pr.findings.push_back(makeFinding(
                S::Critical, "transition_not_completed", "transition",
                std::isnan(r.tTimer) ? "Переход вперёд не завершён: воздушная скорость не достигла AIRSPEED_MIN = " +
                                           num(to.ap.airspeedMin) + " м/с"
                                     : "Переход вперёд не завершён за отведённое время",
                "", std::isnan(r.tTimer) ? 0.0 : 1.0, 0, "",
                "Проверьте Q_TILT_MAX, запас тяги и AIRSPEED_MIN; при Q_TRANS_FAIL > 0 ArduPilot прервёт переход"));
        if (r.transFail)
            pr.findings.push_back(makeFinding(S::Warning, "transition_not_completed", "transition",
                                              "AIRSPEED_WAIT дольше Q_TRANS_FAIL — ArduPilot прервёт переход", "",
                                              r.tTransFail - r.tForwardStart, to.ap.transFailS, "с",
                                              "Увеличьте Q_TILT_MAX или уменьшите AIRSPEED_MIN"));
        if (wantBack && !r.backDone && !r.sim.hitGround && (to.profile == "back" || r.forwardDone))
            pr.findings.push_back(makeFinding(S::Critical, "transition_not_completed", "transition",
                                              "Обратный переход не закончился остановкой", "", 0, 0, "", "Проверьте Q_TRANS_DECEL и запас тяги VTOL"));
        const double lossF = to.height0 - r.fwdHeightMin, lossB = to.height0 - r.backHeightMin;
        const double loss = std::max(std::isfinite(lossF) ? lossF : 0.0, std::isfinite(lossB) ? lossB : 0.0);
        if (loss > hWarn)
            pr.findings.push_back(makeFinding(S::Warning, "transition_height_loss", "transition",
                                              "Потеря высоты при переходе " + num(loss) + " м", "", loss, hWarn, "м",
                                              "Начинайте переход выше; проверьте тягу VTOL в TIMER (Q_TRANSITION_MS) и тангаж"));
        const double gainF = r.fwdHeightMax - to.height0, gainB = r.backHeightMax - to.height0;
        const double gain = std::max(std::isfinite(gainF) ? gainF : 0.0, std::isfinite(gainB) ? gainB : 0.0);
        if (gain > gainWarn)
            pr.findings.push_back(makeFinding(
                S::Warning, "transition_height_gain", "transition",
                "Набор высоты при переходе " + num(gain) + " м" +
                    (std::isfinite(gainB) && gainB >= gain - 1e-9 ? " (обратный переход: крыло несёт при тангаже торможения, роторы VTOL на Q_M_SPIN_MIN)" : ""),
                "", gain, gainWarn, "м",
                "Меньше Q_TRANS_DECEL или Q_BACKTRANS_MS побольше; сверить с логом (QTUN: высота и тангаж при обратном переходе)"));
        const double sat = std::max(std::isfinite(r.fwdRpmSatS) ? r.fwdRpmSatS : 0.0, std::isfinite(r.backRpmSatS) ? r.backRpmSatS : 0.0);
        if (sat > satWarn)
            pr.findings.push_back(makeFinding(S::Warning, "transition_motor_saturation", "transition",
                                              "Моторы VTOL на пределе оборотов (Q_M_SPIN_MAX) " + num(sat) +
                                                  " с. В конце наклона вперёд это свойство логики ArduPilot: tilt_compensate "
                                                  "умножает тягу поворотных на 1/cos наклона",
                                              "", sat, satWarn, "с",
                                              "Сверить с логом полёта (RCOU, QTUN в конце перехода); запас тяги — Q_TILT_MAX, масса"));
        if (!std::isnan(r.tFail)) {
            put("oei_t_fail_s", r.tFail);
            pr.scalars["oei_fail_phase"] = static_cast<double>(r.failPhase);
            pr.scalars["oei_lost_control"] = r.lostControl;
            put("oei_fail_roll_max_deg", r.failRollMax);
            put("oei_fail_pitch_dev_deg", r.failPitchDev);
            put("oei_fail_height_loss_m", r.failHeightLoss);
            put("oei_fail_airspeed_min_mps", r.failSpeedMin);
            if (r.lostControl || r.sim.hitGround)
                pr.findings.push_back(makeFinding(
                    S::Critical, "oei_uncontrollable", "control",
                    "Отказ мотора " + to.failRotor + " в фазе «" + transitionPhaseName(r.failPhase) + "» (t = " + num(r.tFail) +
                        " с): " + (r.lostControl ? "потеря управления" : "касание земли") + ", крен до " + num(r.failRollMax) + "°",
                    "rotor:" + to.failRotor, r.failRollMax, 60, "°",
                    "запас тяги и момента у остальных роторов (решатель oei), высота над землёй, обнаружение отказа в автопилоте"));
            else if (r.failHeightLoss > hWarn)
                pr.findings.push_back(makeFinding(
                    S::Warning, "transition_height_loss", "transition",
                    "После отказа мотора " + to.failRotor + " потеря высоты " + num(r.failHeightLoss) + " м", "rotor:" + to.failRotor,
                    r.failHeightLoss, hWarn, "м", "запас тяги остальных роторов; высота, на которой выполняется режим"));
        } else if (!to.failRotor.empty()) {
            pr.messages.push_back(makeMessage(Message::Level::Warning, "transition: отказ " + to.failRotor + " не наступил (" + r.note + ")"));
        }
        if (r.lostControl) pr.status = Status::Ok;
        if (!r.ok && !r.sim.hitGround && !r.lostControl) pr.status = Status::Error;
    }
};

}  // namespace

void registerTransition(SolverRegistry& reg) {
    reg.add(TransitionSolver().info(), [] { return std::make_unique<TransitionSolver>(); });
}

}  // namespace vtol::physics
