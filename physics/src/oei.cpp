// Отказ мотора (решатель "oei"). Метод и допущения — в vtol/physics/oei.hpp.
#include "vtol/physics/oei.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <memory>
#include <sstream>

#include "vtol/mass.hpp"
#include "vtol/physics/aero_eval.hpp"
#include "vtol/physics/bemt.hpp"
#include "vtol/physics/transition.hpp"
#include "vtol/physics/electric.hpp"
#include "vtol/physics/trim.hpp"

#include "contract_init.hpp"

namespace vtol::physics {

namespace {
const char* kOeiVersion = "0.1.0";
constexpr double kG = 9.80665;

// определитель малой матрицы (Гаусс с выбором ведущего)
double det(std::vector<std::vector<double>> a) {
    const std::size_t n = a.size();
    double d = 1;
    for (std::size_t k = 0; k < n; ++k) {
        std::size_t p = k;
        for (std::size_t i = k + 1; i < n; ++i)
            if (std::abs(a[i][k]) > std::abs(a[p][k])) p = i;
        if (a[p][k] == 0) return 0;
        if (p != k) { std::swap(a[p], a[k]); d = -d; }
        d *= a[k][k];
        for (std::size_t i = k + 1; i < n; ++i) {
            const double f = a[i][k] / a[k][k];
            for (std::size_t j = k; j < n; ++j) a[i][j] -= f * a[k][j];
        }
    }
    return d;
}

int matrixRank(const Matrix& B) {
    std::vector<std::vector<double>> a(B.rows(), std::vector<double>(B.cols()));
    double scale = 0;
    for (std::size_t i = 0; i < B.rows(); ++i)
        for (std::size_t j = 0; j < B.cols(); ++j) { a[i][j] = B(i, j); scale = std::max(scale, std::abs(B(i, j))); }
    const double tol = 1e-10 * std::max(scale, 1e-300);
    int rank = 0;
    std::size_t row = 0;
    for (std::size_t c = 0; c < B.cols() && row < B.rows(); ++c) {
        std::size_t p = row;
        for (std::size_t i = row + 1; i < B.rows(); ++i)
            if (std::abs(a[i][c]) > std::abs(a[p][c])) p = i;
        if (std::abs(a[p][c]) <= tol) continue;
        std::swap(a[p], a[row]);
        for (std::size_t i = row + 1; i < B.rows(); ++i) {
            const double f = a[i][c] / a[row][c];
            for (std::size_t j = c; j < B.cols(); ++j) a[i][j] -= f * a[row][j];
        }
        ++row;
        ++rank;
    }
    return rank;
}
}  // namespace

double acai(const Matrix& B, const std::vector<double>& lo, const std::vector<double>& hi, const std::vector<double>& G,
            int* rankOut) {
    const std::size_t m = B.rows(), n = B.cols();
    const int rk = matrixRank(B);
    if (rankOut) *rankOut = rk;
    if (m < 2 || rk < static_cast<int>(m)) return 0.0;
    std::vector<double> h(n), e(m, 0.0);  // полуширины, B·u_c − G
    for (std::size_t j = 0; j < n; ++j) {
        h[j] = 0.5 * (hi[j] - lo[j]);
        const double uc = 0.5 * (hi[j] + lo[j]);
        for (std::size_t i = 0; i < m; ++i) e[i] += B(i, j) * uc;
    }
    for (std::size_t i = 0; i < m; ++i) e[i] -= G[i];
    double scale = 0;
    for (std::size_t i = 0; i < m; ++i)
        for (std::size_t j = 0; j < n; ++j) scale = std::max(scale, std::abs(B(i, j)));
    double best = std::numeric_limits<double>::infinity();
    const std::size_t k = m - 1;
    std::vector<std::size_t> idx(k);
    for (std::size_t i = 0; i < k; ++i) idx[i] = i;
    std::vector<double> xi(m);
    while (true) {
        // нормаль к столбцам idx: обобщённое векторное произведение (алгебраические дополнения)
        double nrm = 0;
        for (std::size_t c = 0; c < m; ++c) {
            std::vector<std::vector<double>> a(k, std::vector<double>(k));
            for (std::size_t r = 0; r < k; ++r) {
                std::size_t cc = 0;
                for (std::size_t q = 0; q < m; ++q) {
                    if (q == c) continue;
                    a[r][cc++] = B(q, idx[r]);
                }
            }
            xi[c] = ((c % 2) ? -1.0 : 1.0) * det(a);
            nrm += xi[c] * xi[c];
        }
        nrm = std::sqrt(nrm);
        if (nrm > 1e-9 * std::pow(scale, static_cast<double>(k))) {
            for (double& v : xi) v /= nrm;
            double l = 0, pe = 0;
            for (std::size_t j = 0; j < n; ++j) {
                double p = 0;
                for (std::size_t i = 0; i < m; ++i) p += xi[i] * B(i, j);
                l += h[j] * std::abs(p);
            }
            for (std::size_t i = 0; i < m; ++i) pe += xi[i] * e[i];
            best = std::min(best, l - std::abs(pe));
        }
        // следующее сочетание
        std::size_t i = k;
        while (i > 0 && idx[i - 1] == n - k + i - 1) --i;
        if (i == 0) break;
        ++idx[i - 1];
        for (std::size_t j = i; j < k; ++j) idx[j] = idx[j - 1] + 1;
    }
    if (!std::isfinite(best)) return 0.0;
    // численный ноль: равновесие на границе (неуправляемо)
    if (std::abs(best) < 1e-12 * std::max(1.0, scale)) best = 0.0;
    return best;
}

double hoverAcai(const HoverControlSet& s, const std::string& failedId) {
    std::vector<std::size_t> keep;
    for (std::size_t j = 0; j < s.owner.size(); ++j)
        if (failedId.empty() || s.owner[j] != failedId) keep.push_back(j);
    Matrix B(s.B.rows(), keep.size());
    std::vector<double> lo, hi;
    for (std::size_t c = 0; c < keep.size(); ++c) {
        for (std::size_t i = 0; i < s.B.rows(); ++i) B(i, c) = s.B(i, keep[c]);
        lo.push_back(s.lo[keep[c]]);
        hi.push_back(s.hi[keep[c]]);
    }
    return acai(B, lo, hi, s.G);
}

namespace {

std::string fmt2(double v) { char b[32]; std::snprintf(b, sizeof b, "%.2f", v); return b; }
std::string fmt3(double v) { char b[32]; std::snprintf(b, sizeof b, "%.3f", v); return b; }

const Motor* motorOf(const Aircraft& ac, const Rotor& r) {
    for (const auto& m : ac.motors)
        if (m.id == r.motorId) return &m;
    return nullptr;
}

class OeiSolver final : public ISolver {
public:
    const SolverInfo& info() const override {
        static const SolverInfo i = withDrive(makeInfo(
            "oei", "Отказ мотора",
            "Висение: индекс ACAI (Du et al., JGCD 2015) — запас сил и моментов без каждого ротора; полёт вперёд: "
            "балансировка 6 уравнений без ротора, при её отсутствии — планирование с наименьшим углом снижения",
            CapTrim | CapRotor | CapSurface3D | CapViscous, kOeiVersion,
            std::vector<SolverInfo::Option>{
                makeOption("mode", "Режим", "auto", "auto — висение при V < vHoverMax, иначе полёт вперёд; hover; forward"),
                makeOption("vHoverMax", "Граница висения, м/с", "3", ""),
                makeOption("failed", "Отказывающие роторы", "all", "all — по очереди каждый работающий; или id через запятую"),
                makeOption("tiltAuthorityDeg", "Векторное управление наклоном, ±°", "10",
                           "линеаризация вокруг висения (Q_TILT_YAW_ANGLE ArduPilot); 0 — без наклона; если не задано, "
                           "а paramFile/params заданы — Q_TILT_YAW_ANGLE при Q_TILT_TYPE 2, иначе 0"),
                makeOption("paramFile", "Файл параметров ArduPilot", "", "путь к .param (для Q_TILT_TYPE и Q_TILT_YAW_ANGLE)"),
                makeOption("params", "Параметры ArduPilot", "", "ИМЯ=значение через запятую поверх файла"),
                makeOption("thrustMaxFraction", "Доля предельной тяги", "1", "например, Q_M_SPIN_MAX по тяге"),
                makeOption("marginLow", "Порог малого ACAI", "0.05", "ACAI в долях W (сила) и W·L_max (момент, L_max — наибольшее плечо ротора), не «% веса»: Warning oei_control_margin_low"),
                makeOption("trimCheck", "Проверить балансировкой", "1", "висение: баланс 6 уравнений без ротора (сверка с ACAI)"),
                makeOption("gammaMaxDeg", "Наибольший угол планирования, °", "25", ""),
                makeOption("bankMaxDeg", "Наибольший крен в полёте без мотора, °", "5",
                           "прямолинейный полёт с креном без скольжения (FAR 25.149: до 5°)"),
                makeOption("rotorSet", "Работающие роторы в полёте", "all", "как у trim"),
                makeOption("mass", "Масса, кг", "", "если в проекте нет масс"),
                makeOption("nSpanWing", "Панелей по размаху (крыло)", "12", ""),
                makeOption("nChord", "Панелей по хорде", "3", ""),
                makeOption("nPsi", "Точек по азимуту", "8", "")}));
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
            const EvalOptions eo = evalOptionsFrom(oo, "trim");
            TrimOptions to;
            to.full6 = true;
            to.massOverride = optNum(o, "mass", 0);
            std::string mode = optStr(o, "mode", "auto");
            if (mode == "auto") mode = fc.airspeed < optNum(o, "vHoverMax", 3) ? "hover" : "forward";
            if (mode == "hover") hover(ac, fc, o, eo, to, sink, pr);
            else forward(ac, fc, o, eo, to, sink, pr);
        } catch (const std::exception& e) {
            pr.status = Status::Error;
            pr.messages.push_back(makeMessage(Message::Level::Error, std::string("oei: ") + e.what()));
        }
        return pr;
    }

private:
    static SolverInfo withDrive(SolverInfo i) {
        i.options.push_back(makeOption("drive", "Привод", "auto", "auto — модель electric, если у мотора заданы R0/I0; eta; electric"));
        i.options.push_back(makeOption("driveEfficiency", "КПД мотор+регулятор", "0.8", "если привод не по модели"));
        return i;
    }

    static std::vector<std::string> failedList(const std::map<std::string, std::string>& o,
                                               const std::vector<std::string>& working) {
        const std::string spec = optStr(o, "failed", "all");
        if (spec.empty() || spec == "all") return working;
        std::vector<std::string> out;
        std::stringstream ss(spec);
        for (std::string t; std::getline(ss, t, ',');)
            if (std::find(working.begin(), working.end(), t) != working.end()) out.push_back(t);
        return out;
    }

    // ---------------------------------------------------------------- висение
    static void hover(const Aircraft& ac, const FlightCondition& fc, const std::map<std::string, std::string>& o,
                      const EvalOptions& eo, const TrimOptions& to, const ProgressSink& sink, PointResult& pr) {
        sink.report(0.05, "балансировка висения");
        const TrimResult tr = trimAircraft(ac, fc, eo, to);
        MassProperties mp = tr.mass;
        if (mp.mass <= 0) {
            pr.status = Status::InvalidInput;
            pr.messages.push_back(makeMessage(Message::Level::Error, "oei: нет масс (aircraft.masses или опция mass)"));
            return;
        }
        pr.scalars["oei_nominal_trim_feasible"] = tr.feasible ? 1 : 0;
        pr.scalars["mass_kg"] = mp.mass;
        const double W = mp.mass * kG;
        const Vec3 cg = mp.cg;
        const Vec3 va = airVelocity(fc);
        BemtOptions bo = eo.bemt;
        bo.rho = fc.atm.rho; bo.mu = fc.atm.mu; bo.a = fc.atm.a;
        double tiltAuthDef = 10;
        if (!o.count("tiltAuthorityDeg") && (!optStr(o, "paramFile", "").empty() || !optStr(o, "params", "").empty())) {
            const ArduTransitionParams ap = arduTransitionParams(arduParamsFromOptions(o));
            tiltAuthDef = ap.tiltType == 2 ? ap.tiltYawAngleDeg : 0.0;
            pr.scalars["oei_tilt_authority_deg"] = tiltAuthDef;
        }
        const double tiltAuth = std::max(0.0, optNum(o, "tiltAuthorityDeg", tiltAuthDef));
        const double tFrac = std::clamp(optNum(o, "thrustMaxFraction", 1.0), 0.0, 1.0);

        struct Col { std::string id, kind; Vec3 F, M; double lo, hi; };
        std::vector<Col> cols;
        std::vector<std::string> working;
        double arm = 0;
        int nWorking = 0;
        for (const auto& r : ac.rotors) {
            auto it = fc.rotors.find(r.id);
            if (it != fc.rotors.end() && !it->second.enabled) continue;
            ++nWorking;
        }
        for (const auto& r : ac.rotors) {
            auto it = fc.rotors.find(r.id);
            if (it != fc.rotors.end() && !it->second.enabled) continue;
            const double tilt = rotorTilt(r, fc);
            const RotorPose pose = rotorPose(r, tilt);
            const BladeGeom blade = makeBlade(r, bo);
            // предельные обороты: ход по Kv·U и окружной скорости, и предел привода под нагрузкой
            double wMax = rotorOmegaMax(ac, r, fc.atm.a);
            double Th = W / std::max(nWorking, 1);
            for (const auto& re : tr.eval.rotors)
                if (re.id == r.id) {
                    if (re.electricModel && re.electric.omegaMaxUnderLoad > 0) wMax = std::min(wMax, re.electric.omegaMaxUnderLoad);
                    if (tr.converged && re.result.thrust > 0) Th = re.result.thrust;
                }
            // паспортный ток мотора
            const Motor* mot = motorOf(ac, r);
            const bool useElectric = mot && !ac.batteries.empty() && mot->maxCurrent > 0 && mot->kv > 0 &&
                                     (eo.drive == "electric" || (eo.drive == "auto" && (mot->r0 > 0 || mot->i0 > 0)));
            if (useElectric) {
                auto current = [&](double w) {
                    const RotorResult rr = rotorLoads(r, blade, tilt, w, va, cg, bo);
                    return electricPoint(*mot, ac.batteries.front(), w, std::max(rr.torque, 0.0), std::max(nWorking, 1), eo.electric)
                        .currentMotor;
                };
                if (current(wMax) > mot->maxCurrent) {
                    double lo = 0.2 * wMax, hi = wMax;
                    for (int k = 0; k < 40; ++k) {
                        const double mid = 0.5 * (lo + hi);
                        if (current(mid) > mot->maxCurrent) hi = mid; else lo = mid;
                    }
                    wMax = lo;
                    pr.scalars["oei_current_limited_" + r.id] = 1;
                }
            }
            const RotorResult rmax = rotorLoads(r, blade, tilt, wMax, va, cg, bo);
            const double Tmax = tFrac * std::max(rmax.thrust, 0.0);
            const double kmu = rmax.thrust > 0 ? rmax.torque / rmax.thrust : 0;
            const double sgn = r.spin > 0 ? 1.0 : -1.0;  // реакция на планер = spin·Q·n (CONTRACT, README physics)
            pr.scalars["oei_Tmax_" + r.id + "_N"] = Tmax;
            pr.scalars["oei_kmu_" + r.id + "_m"] = kmu;
            pr.scalars["oei_omega_max_" + r.id + "_rpm"] = wMax * 60 / (2 * kPi);
            working.push_back(r.id);
            const Vec3 arv = pose.hub - cg;
            arm = std::max(arm, std::hypot(arv.x, arv.y));
            cols.push_back({r.id, "thrust", pose.axis, arv.cross(pose.axis) + pose.axis * (sgn * kmu), 0.0, Tmax});
            // векторное управление: линеаризация по наклону вокруг текущего угла при тяге висения
            const double tlo = std::max(std::min(r.tiltMinDeg, r.tiltMaxDeg) - tilt, -tiltAuth);
            const double thi = std::min(std::max(r.tiltMinDeg, r.tiltMaxDeg) - tilt, tiltAuth);
            if (tiltAuth > 0 && thi - tlo > 1e-6) {
                const double h = 0.5;
                const RotorPose p1 = rotorPose(r, tilt + h), p0 = rotorPose(r, tilt - h);
                auto wr = [&](const RotorPose& p, Vec3& F, Vec3& M) {
                    F = p.axis * Th;
                    M = (p.hub - cg).cross(F) + p.axis * (sgn * kmu * Th);
                };
                Vec3 F1, M1, F0, M0;
                wr(p1, F1, M1);
                wr(p0, F0, M0);
                // столбец на градус: управление — отклонение наклона в градусах
                cols.push_back({r.id, "tilt", (F1 - F0) / (2 * h), (M1 - M0) / (2 * h), tlo, thi});
            }
        }
        if (working.empty()) {
            pr.status = Status::InvalidInput;
            pr.messages.push_back(makeMessage(Message::Level::Error, "oei: нет работающих роторов"));
            return;
        }
        arm = std::max(arm, 1e-3);
        HoverControlSet s;
        s.B = Matrix(4, cols.size());
        s.weightN = W;
        s.armM = arm;
        for (std::size_t j = 0; j < cols.size(); ++j) {
            s.B(0, j) = cols[j].F.z / W;
            s.B(1, j) = cols[j].M.x / (W * arm);
            s.B(2, j) = cols[j].M.y / (W * arm);
            s.B(3, j) = cols[j].M.z / (W * arm);
            s.lo.push_back(cols[j].lo);
            s.hi.push_back(cols[j].hi);
            s.owner.push_back(cols[j].id);
            s.kind.push_back(cols[j].kind);
        }
        s.G = {1, 0, 0, 0};
        pr.scalars["oei_arm_m"] = arm;
        const double rho0 = hoverAcai(s, "");
        pr.scalars["oei_acai_nominal"] = rho0;
        const double low = optNum(o, "marginLow", 0.05);
        if (rho0 <= 0)
            pr.findings.push_back(makeFinding(DesignFinding::Severity::Critical, "oei_uncontrollable", "control",
                                   "Даже без отказа в висении нет запаса сил и моментов (ACAI " + fmt3(rho0) + ")",
                                   "aircraft", rho0, 0, "", "больше тяги, плечи роторов, разные направления вращения"));
        const bool trimCheck = optNum(o, "trimCheck", 1) != 0;
        const auto failed = failedList(o, working);
        std::size_t k = 0;
        for (const auto& id : failed) {
            if (sink.isCancelled()) { pr.status = Status::Cancelled; return; }
            sink.report(0.1 + 0.9 * static_cast<double>(k++) / std::max<std::size_t>(failed.size(), 1), "отказ " + id);
            const double rho = hoverAcai(s, id);
            pr.scalars["oei_acai_" + id] = rho;
            pr.scalars["oei_controllable_" + id] = rho > 0 ? 1 : 0;
            if (trimCheck) {
                FlightCondition f = fc;
                f.rotors[id].enabled = false;
                const TrimResult t = trimAircraft(ac, f, eo, to);
                pr.scalars["oei_trim_feasible_" + id] = t.feasible ? 1 : 0;
                if ((t.feasible ? 1 : 0) != (rho > 0 ? 1 : 0))
                    pr.messages.push_back(makeMessage(
                        Message::Level::Warning,
                        "oei: при отказе " + id + " ACAI " + fmt3(rho) + " и балансировка (" + (t.feasible ? "есть" : "нет") +
                            ") расходятся — граница близко или нелинейность наклона/обдува"));
            }
            if (rho <= 0)
                pr.findings.push_back(makeFinding(
                    DesignFinding::Severity::Critical, "oei_uncontrollable", "control",
                    "При отказе ротора " + id + " в висении нет баланса сил и моментов (ACAI " + fmt3(rho) + ")",
                    "rotor:" + id, rho, 0, "",
                    "минимум 6 роторов с подходящим порядком вращения (например, PPNNPN), запас тяги, векторное управление"));
            else if (rho < low)
                pr.findings.push_back(makeFinding(
                    DesignFinding::Severity::Warning, "oei_control_margin_low", "control",
                    "При отказе ротора " + id + " в висении запас управления мал (ACAI " + fmt3(rho) +
                        " в долях W и W·L_max, L_max — наибольшее плечо)", "rotor:" + id,
                    rho, low, "", "запас тяги остальных роторов, плечи, векторное управление"));
        }
    }

    // ---------------------------------------------------------------- полёт вперёд
    static void forward(const Aircraft& ac, const FlightCondition& fc, const std::map<std::string, std::string>& o,
                        const EvalOptions& eo, const TrimOptions& to, const ProgressSink& sink, PointResult& pr) {
        sink.report(0.05, "балансировка без отказа");
        const RotorSetTrim base = trimWithRotorSet(ac, fc, eo, to, optStr(o, "rotorSet", "all"));
        pr.scalars["oei_nominal_trim_feasible"] = base.trim.feasible ? 1 : 0;
        if (base.trim.mass.mass <= 0) {
            pr.status = Status::InvalidInput;
            pr.messages.push_back(makeMessage(Message::Level::Error, "oei: нет масс (aircraft.masses или опция mass)"));
            return;
        }
        pr.scalars["mass_kg"] = base.trim.mass.mass;
        if (base.trim.feasible) pr.scalars["oei_nominal_power_W"] = base.trim.eval.electricPower;
        const double gMax = std::max(1.0, optNum(o, "gammaMaxDeg", 25));
        const auto failed = failedList(o, base.used);
        std::size_t k = 0;
        for (const auto& id : failed) {
            if (sink.isCancelled()) { pr.status = Status::Cancelled; return; }
            sink.report(0.1 + 0.9 * static_cast<double>(k++) / std::max<std::size_t>(failed.size(), 1), "отказ " + id);
            FlightCondition f = base.fc;
            f.rotors[id].enabled = false;
            f.rotors[id].rpm = 0;
            TrimOptions t2 = to;
            t2.freeBank = true;  // несимметричная тяга: боковую силу руля направления держит крен (без скольжения)
            t2.bankMaxDeg = std::max(0.0, optNum(o, "bankMaxDeg", 5));
            // балансировка при данном γ: сначала минимум мощности (тяга ≥ 0); если Ньютон упёрся в границу
            // «нулевой тяги» — шаг минимальной нормы (решение может требовать торможения винтом, см. ниже)
            auto attempt = [&](double g) {
                TrimOptions t3 = t2;
                t3.gammaDeg = g;
                TrimResult t = trimAircraft(ac, f, eo, t3);
                if (!t.feasible) {
                    t3.allocation = TrimOptions::Allocation::MinNorm;
                    TrimResult t4 = trimAircraft(ac, f, eo, t3);
                    if (t4.feasible) {
                        t = t4;
                        // роторы с отрицательной тягой — на холостой (остановлены, с сопротивлением): решение с T ≥ 0
                        FlightCondition fi = f;
                        bool neg = false;
                        for (const auto& re : t4.eval.rotors)
                            if (re.active && re.result.thrust < 0) { fi.rotors[re.id].enabled = false; neg = true; }
                        if (neg) {
                            TrimResult t5 = trimAircraft(ac, fi, eo, t3);
                            if (t5.feasible) t = t5;
                        }
                    }
                }
                return t;
            };
            TrimResult tr = attempt(0);
            double gamma = 0;
            bool glide = false;
            if (!tr.feasible) {
                glide = true;
                gamma = std::nan("");
                // работающие роторы остались: наименьшее снижение — наибольший выполнимый γ < 0 (поиск по γ)
                bool anyFree = false;
                for (const auto& u : base.used) anyFree |= u != id;
                if (anyFree) {
                    double bad = 0, good = std::nan("");
                    for (double g : {-1.0, -2.0, -4.0, -8.0, -16.0, -gMax}) {
                        if (g < -gMax) break;
                        TrimResult t = attempt(g);
                        if (t.feasible) { good = g; tr = t; break; }
                        bad = g;
                    }
                    if (std::isfinite(good)) {
                        for (int it = 0; it < 7; ++it) {
                            const double mid = 0.5 * (bad + good);
                            TrimResult t = attempt(mid);
                            if (t.feasible) { good = mid; tr = t; } else bad = mid;
                        }
                        gamma = good;
                    }
                }
                // роторов нет (или поиск не нашёл): γ — неизвестная, остальные роторы выключены — планирование
                if (!std::isfinite(gamma)) {
                    FlightCondition fg = f;
                    for (const auto& u : base.used) fg.rotors[u].enabled = false;
                    TrimOptions t3 = t2;
                    t3.freeGamma = true;
                    t3.gammaMinDeg = -gMax;
                    t3.gammaMaxDeg = 0;
                    t3.gammaDeg = -3;
                    TrimResult tg = trimAircraft(ac, fg, eo, t3);
                    tr = tg;
                    if (tg.feasible) {
                        gamma = tg.gammaDeg;
                        if (anyFree) pr.scalars["oei_glide_all_off_" + id] = 1;
                    }
                }
            }
            const bool controllable = tr.feasible && std::isfinite(gamma);
            // баланс, которому нужна отрицательная тяга (торможение винтом регулятором), — не обычный режим:
            // горизонт с ним не считается выполнимым, выдаётся находка oei_no_level_flight
            bool negThrust = false;
            for (const auto& re : tr.eval.rotors) negThrust |= re.active && re.result.thrust < 0;
            pr.scalars["oei_controllable_" + id] = controllable ? 1 : 0;
            pr.scalars["oei_level_feasible_" + id] = controllable && !glide && !negThrust ? 1 : 0;
            if (!controllable) {
                pr.findings.push_back(makeFinding(
                    DesignFinding::Severity::Critical, "oei_uncontrollable", "control",
                    "При отказе ротора " + id + " на " + fmt2(fc.airspeed) + " м/с нет баланса сил и моментов ни в горизонте, ни в планировании до " +
                        fmt2(gMax) + "°",
                    "rotor:" + id, 0, 0, "", "запас рулей (рыскание/крен), центровка, векторное управление"));
                continue;
            }
            pr.scalars["oei_gamma_deg_" + id] = gamma;
            {
                std::string idled;
                for (const auto& u : base.used) {
                    if (u == id) continue;
                    bool act = false;
                    for (const auto& re : tr.eval.rotors) act |= re.id == u && re.active;
                    if (!act) {
                        pr.scalars["oei_idle_" + id + "_" + u] = 1;
                        idled += (idled.empty() ? "" : ", ") + u;
                    }
                }
                if (!idled.empty())
                    pr.messages.push_back(makeMessage(Message::Level::Info, "oei: без " + id + " баланс найден с остановленными " + idled +
                                                                                " (иначе нужна отрицательная тяга)"));
            }
            pr.scalars["oei_sink_mps_" + id] = -fc.airspeed * std::sin(deg2rad(gamma)) + 0.0;
            pr.scalars["oei_alpha_deg_" + id] = tr.alphaDeg;
            pr.scalars["oei_bank_deg_" + id] = tr.bankDeg;
            pr.scalars["oei_power_W_" + id] = tr.eval.electricPower;
            for (const auto& [c, v] : tr.controlsDeg) pr.scalars["oei_" + id + "_" + c + "_deg"] = v;
            // доля хода рулей
            double usage = 0;
            for (const auto& s : ac.surfaces)
                for (const auto& cs : s.controls)
                    for (const char* suf : {"_sym", "_anti"}) {
                        auto it = tr.controlsDeg.find(cs.name + suf);
                        if (it == tr.controlsDeg.end()) continue;
                        const double lim = it->second >= 0 ? cs.maxDeg : -cs.minDeg;
                        if (lim > 0) usage = std::max(usage, std::abs(it->second) / lim);
                    }
            pr.scalars["oei_control_usage_" + id] = usage;
            // ток остальных моторов
            double iMax = 0;
            std::string iMaxRotor;
            double iLimit = 0;
            for (const auto& re : tr.eval.rotors) {
                if (!re.active || !re.electricModel) continue;
                for (const auto& r : ac.rotors)
                    if (r.id == re.id) {
                        const Motor* m = motorOf(ac, r);
                        if (re.electric.currentMotor > iMax) {
                            iMax = re.electric.currentMotor;
                            iMaxRotor = r.id;
                            iLimit = m ? m->maxCurrent : 0;
                        }
                    }
            }
            if (iMax > 0) pr.scalars["oei_current_max_A_" + id] = iMax;
            for (const auto& re : tr.eval.rotors)
                if (re.active && re.result.thrust < 0) {
                    pr.scalars["oei_negative_thrust_" + id + "_" + re.id + "_N"] = re.result.thrust;
                    pr.findings.push_back(makeFinding(
                        DesignFinding::Severity::Warning, "oei_no_level_flight", "performance",
                        "При отказе " + id + " баланс есть только с отрицательной тягой ротора " + re.id + " (" + fmt2(re.result.thrust) +
                            " Н): нужно торможение винтом регулятором, обычный режим его не даёт",
                        "rotor:" + re.id, re.result.thrust, 0, "Н",
                        "рули с запасом по рысканию/тангажу, другой набор работающих роторов, активное торможение ESC"));
                }
            if (iLimit > 0 && iMax > iLimit)
                pr.findings.push_back(makeFinding(
                    DesignFinding::Severity::Warning, "motor_overload", "performance",
                    "При отказе " + id + " ток мотора " + iMaxRotor + " " + fmt2(iMax) + " А больше паспортного " + fmt2(iLimit) + " А",
                    "rotor:" + iMaxRotor, iMax, iLimit, "А", "мотор/винт с запасом по току, меньше масса или выше скорость"));
            if (glide && gamma < 0)
                pr.findings.push_back(makeFinding(
                    DesignFinding::Severity::Warning, "oei_no_level_flight", "performance",
                    "При отказе ротора " + id + " на " + fmt2(fc.airspeed) + " м/с горизонтальный полёт невозможен: планирование " +
                        fmt2(-gamma) + "°, снижение " + fmt2(pr.scalars["oei_sink_mps_" + id]) + " м/с",
                    "rotor:" + id, -gamma, 0, "град", "запас тяги остальных роторов в крейсере или посадка по-самолётному"));
        }
    }
};

}  // namespace

void registerOei(SolverRegistry& reg) {
    reg.add(OeiSolver().info(), [] { return std::make_unique<OeiSolver>(); });
}

}  // namespace vtol::physics
