// Решатель "sim6dof" по контракту ISolver: движение по времени (sim6dof.hpp) для ядра и GUI.
//
// Начальное состояние: start=trim (по умолчанию) — балансировка по шести уравнениям в точке расчёта
// (как решатель trim с full6 = 1, но с жёстким допуском, иначе невязка балансировки сама уводит аппарат);
// start=state — условие расчёта как есть (V, α, β, рули, обороты), горизонтальный полёт θ = α, без вращения.
// Программа входов (inputs) по умолчанию задаётся приращениями к начальным входам (relative = 1).
#include <cmath>
#include <memory>
#include <sstream>
#include <stdexcept>

#include "vtol/physics/aero_eval.hpp"
#include "vtol/physics/sim6dof.hpp"
#include "vtol/physics/trim.hpp"
#include "vtol/physics/util.hpp"
#include "vtol/solver.hpp"

#include "contract_init.hpp"

namespace vtol::physics {

namespace {

std::string trimSpaces(const std::string& s) {
    const auto a = s.find_first_not_of(" \t\r\n");
    if (a == std::string::npos) return "";
    const auto b = s.find_last_not_of(" \t\r\n");
    return s.substr(a, b - a + 1);
}

double parseNumber(const std::string& s, const std::string& where) {
    const std::string t = trimSpaces(s);
    std::size_t used = 0;
    double v = 0;
    try {
        v = std::stod(t, &used);
    } catch (...) {
        throw std::invalid_argument("inputs: не число «" + t + "» в " + where);
    }
    if (used != t.size() || !std::isfinite(v)) throw std::invalid_argument("inputs: не число «" + t + "» в " + where);
    return v;
}

struct CancelledRun {};

}  // namespace

InputSchedule parseInputSchedule(const std::string& text) {
    InputSchedule sch;
    std::stringstream ss(text);
    for (std::string chan; std::getline(ss, chan, ';');) {
        chan = trimSpaces(chan);
        if (chan.empty()) continue;
        const auto eq = chan.find('=');
        if (eq == std::string::npos) throw std::invalid_argument("inputs: нет '=' в канале «" + chan + "»");
        const std::string key = trimSpaces(chan.substr(0, eq));
        const auto colon = key.find(':');
        const std::string kind = colon == std::string::npos ? key : key.substr(0, colon);
        const std::string id = colon == std::string::npos ? "" : trimSpaces(key.substr(colon + 1));
        const bool needsId = kind == "ctl" || kind == "rpm" || kind == "tilt" || kind == "on";
        if (!(needsId || kind == "fx" || kind == "fz"))
            throw std::invalid_argument("inputs: неизвестный канал «" + key + "» (ctl:, rpm:, tilt:, on:, fx, fz)");
        if (needsId && id.empty()) throw std::invalid_argument("inputs: у канала «" + key + "» нет id");
        if (!needsId && colon != std::string::npos) throw std::invalid_argument("inputs: у канала «" + kind + "» не бывает id");
        if (sch.channels.count(key)) throw std::invalid_argument("inputs: канал «" + key + "» задан дважды");
        std::vector<std::pair<double, double>> pts;
        std::stringstream ps(chan.substr(eq + 1));
        for (std::string pt; std::getline(ps, pt, ',');) {
            pt = trimSpaces(pt);
            if (pt.empty()) continue;
            const auto c = pt.find(':');
            if (c == std::string::npos) throw std::invalid_argument("inputs: точка «" + pt + "» канала «" + key + "» не в виде t:значение");
            const double t = parseNumber(pt.substr(0, c), "канале «" + key + "»");
            const double v = parseNumber(pt.substr(c + 1), "канале «" + key + "»");
            if (t < 0) throw std::invalid_argument("inputs: t < 0 в канале «" + key + "»");
            if (!pts.empty() && t <= pts.back().first)
                throw std::invalid_argument("inputs: t не возрастает в канале «" + key + "»");
            pts.push_back({t, v});
        }
        if (pts.empty()) throw std::invalid_argument("inputs: в канале «" + key + "» нет точек");
        sch.channels[key] = std::move(pts);
    }
    return sch;
}

namespace {

class Sim6dofSolver final : public ISolver {
public:
    const SolverInfo& info() const override {
        static const SolverInfo i = makeInfo(
            "sim6dof", "Полёт по времени (6 степеней свободы)",
            "Твёрдое тело 6DOF, Рунге–Кутта 4, кватернион; силы — VLM + BEMT + струи (как trim) на каждом шаге; "
            "квазистационарная аэродинамика; гироскопика роторов",
            CapTrim | CapRotor | CapSurface3D | CapInteraction | CapViscous | CapUnsteady, "0.1.0",
            std::vector<SolverInfo::Option>{
                makeOption("start", "Начальное состояние", "trim",
                           "trim — балансировка в точке (6 уравнений); state — условие расчёта как есть (θ = α, без вращения)"),
                makeOption("inputs", "Программа входов", "",
                           "каналы через ';': ключ=t:значение,…; ключи ctl:<руль>, rpm:<ротор>, tilt:<ротор>, on:<ротор>, fx, fz (Н); "
                           "пример ctl:elevator_sym=0:0,0.5:-3,1:0"),
                makeOption("relative", "Входы — приращения", "1",
                           "1 — значения inputs прибавляются к начальным (балансировочным) рулям, оборотам, наклону; 0 — абсолютные"),
                makeOption("dt", "Шаг, с", "0.02", "Рунге–Кутта 4; с винтами ~4 расчёта сил по ~45 мс на шаг"),
                makeOption("tEnd", "Время, с", "5", ""),
                makeOption("outputEvery", "Вывод каждого n-го шага", "1", ""),
                makeOption("height", "Высота над землёй в начале, м", "",
                           "пусто — высота над землёй точки, если задана, иначе 100"),
                makeOption("groundEffect", "Влияние земли", "0", "1 — по текущей высоте"),
                makeOption("stopAtGround", "Остановка у земли", "1", ""),
                makeOption("windN", "Ветер на север, м/с", "0", "постоянный, оси NED (направление движения — север)"),
                makeOption("windE", "Ветер на восток, м/с", "0", ""),
                makeOption("windD", "Ветер вниз, м/с", "0", ""),
                makeOption("jointQuantDeg", "Шаг углов поворотных узлов, °", "1", "реже — быстрее (матрица VLM)"),
                makeOption("trimTolForce", "Допуск балансировки по силе, Н", "0.01", "start=trim"),
                makeOption("trimTolMoment", "Допуск балансировки по моменту, Н·м", "0.001", "start=trim"),
                makeOption("rotorSet", "Работающие роторы", "all", "как у trim"),
                makeOption("freeControls", "Свободные рули балансировки", "", "через запятую; пусто — все"),
                makeOption("mass", "Масса, кг", "", "если в проекте нет масс (моменты инерции всё равно нужны из масс)"),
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
            oo["fields"] = "0";
            const EvalOptions eo = evalOptionsFrom(oo, "trim");  // струи винтов включены, как у trim

            const InputSchedule sch0 = parseInputSchedule(optStr(o, "inputs", ""));
            const std::string start = optStr(o, "start", "trim");
            if (start != "trim" && start != "state") throw std::invalid_argument("start: trim или state");

            FlightCondition base = fc;
            SimState s0;
            SimInputs in0;
            sink.report(0.0, start == "trim" ? "балансировка" : "начальное состояние");
            if (start == "trim") {
                TrimOptions to;
                to.full6 = true;
                to.tolForce = optNum(o, "trimTolForce", 0.01);
                to.tolMoment = optNum(o, "trimTolMoment", 0.001);
                to.massOverride = optNum(o, "mass", 0);
                std::stringstream fs(optStr(o, "freeControls", ""));
                for (std::string t; std::getline(fs, t, ',');) if (!t.empty()) to.freeControls.push_back(t);
                const RotorSetTrim rs = trimWithRotorSet(ac, fc, eo, to, optStr(o, "rotorSet", "all"));
                const TrimResult& tr = rs.trim;
                base = rs.fc;
                base.alphaDeg = tr.alphaDeg;
                base.betaDeg = 0;
                s0 = stateFromTrim(base, tr.alphaDeg);
                in0 = inputsFromTrim(base, tr);
                pr.scalars["trim_converged"] = tr.converged;
                pr.scalars["trim_alpha_deg"] = tr.alphaDeg;
                for (auto& [k, v] : tr.controlsDeg) pr.scalars["trim_" + k + "_deg"] = v;
                for (auto& [k, v] : tr.rpm) pr.scalars["trim_rpm_" + k] = v;
                double rmax = 0;
                for (double r : tr.residual) rmax = std::max(rmax, std::abs(r));
                pr.scalars["trim_residual_max"] = rmax;
                if (!tr.converged) {
                    pr.status = Status::NotConverged;
                    pr.messages.push_back(makeMessage(Message::Level::Warning,
                                                      "sim6dof: балансировка не сошлась с допуском trimTolForce/trimTolMoment "
                                                      "(невязка " + std::to_string(rmax) +
                                                          "); движение начинается не из равновесия"));
                }
                if (!tr.note.empty()) pr.messages.push_back(makeMessage(Message::Level::Info, tr.note));
            } else {
                const double a = deg2rad(fc.alphaDeg), b = deg2rad(fc.betaDeg);
                s0.vBody = {fc.airspeed * std::cos(a) * std::cos(b), fc.airspeed * std::sin(b),
                            fc.airspeed * std::sin(a) * std::cos(b)};
                s0.quat = quatFromEuler(0, a, 0);
                in0.controlsDeg = fc.controlsDeg;
                in0.rotors = fc.rotors;
                if (fc.omega.x != 0 || fc.omega.y != 0 || fc.omega.z != 0)
                    pr.messages.push_back(makeMessage(Message::Level::Info,
                                                      "sim6dof: угловые скорости условия не берутся, старт без вращения"));
            }
            if (sink.isCancelled()) { pr.status = Status::Cancelled; return pr; }
            pr.condition = base;  // начальное условие (после балансировки)
            for (const auto& [k, v] : in0.controlsDeg) pr.condition.controlsDeg[k] = v;
            for (const auto& [k, r] : in0.rotors) pr.condition.rotors[k] = r;

            // программа входов: приращения → абсолютные значения
            InputSchedule sch = sch0;
            if (optNum(o, "relative", 1) != 0) {
                for (auto& [key, pts] : sch.channels) {
                    const auto c = key.find(':');
                    const std::string kind = c == std::string::npos ? key : key.substr(0, c);
                    const std::string id = c == std::string::npos ? "" : key.substr(c + 1);
                    double b0 = 0;
                    if (kind == "ctl") {
                        auto it = in0.controlsDeg.find(id);
                        b0 = it == in0.controlsDeg.end() ? 0 : it->second;
                    } else if (kind == "rpm" || kind == "tilt") {
                        auto it = in0.rotors.find(id);
                        if (it != in0.rotors.end()) b0 = kind == "rpm" ? it->second.rpm : it->second.tiltDeg;
                    } else if (kind == "fx") b0 = in0.extraForceBody.x;
                    else if (kind == "fz") b0 = in0.extraForceBody.z;
                    if (kind == "on") continue;
                    for (auto& p : pts) p.second += b0;
                }
            }
            for (const auto& [key, pts] : sch.channels) {
                const auto c = key.find(':');
                const std::string kind = key.substr(0, c == std::string::npos ? key.size() : c);
                const std::string id = c == std::string::npos ? "" : key.substr(c + 1);
                if (kind == "rpm" || kind == "tilt" || kind == "on") {
                    bool found = false;
                    for (const auto& r : ac.rotors) found = found || r.id == id;
                    if (!found) throw std::invalid_argument("inputs: нет ротора «" + id + "»");
                }
            }

            SimOptions so;
            so.eval = eo;
            so.dt = optNum(o, "dt", 0.02);
            so.tEnd = optNum(o, "tEnd", 5);
            so.outputEvery = static_cast<int>(optNum(o, "outputEvery", 1));
            so.windNED = {optNum(o, "windN", 0), optNum(o, "windE", 0), optNum(o, "windD", 0)};
            so.altitude0 = optNum(o, "height", fc.heightAboveGround >= 0 ? fc.heightAboveGround : 100.0);
            so.groundEffect = optNum(o, "groundEffect", 0) != 0;
            so.stopAtGround = optNum(o, "stopAtGround", 1) != 0;
            so.jointQuantDeg = optNum(o, "jointQuantDeg", 1.0);
            so.massOverride = optNum(o, "mass", 0);
            if (!(so.dt > 0) || !(so.tEnd > 0)) throw std::invalid_argument("dt и tEnd должны быть > 0");
            // скорость состояния — относительно Земли: воздушная скорость начала + ветер (в связанных осях)
            if (so.windNED.x != 0 || so.windNED.y != 0 || so.windNED.z != 0) {
                const auto& q = s0.quat;  // тело → NED; ветер в тело: R(q)ᵀ·w
                const double w = q[0], x = q[1], y = q[2], z = q[3];
                const Vec3 W = so.windNED;
                const double R[3][3] = {{1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)},
                                        {2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)},
                                        {2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)}};
                s0.vBody.x += R[0][0] * W.x + R[1][0] * W.y + R[2][0] * W.z;
                s0.vBody.y += R[0][1] * W.x + R[1][1] * W.y + R[2][1] * W.z;
                s0.vBody.z += R[0][2] * W.x + R[1][2] * W.y + R[2][2] * W.z;
            }
            if (so.tEnd / so.dt > 2e5) throw std::invalid_argument("слишком много шагов (tEnd/dt > 200000)");

            // прогресс и отмена — через контроллер (вызывается на каждом шаге)
            const double tEnd = so.tEnd;
            const SimController ctl = [&sink, tEnd](const SimState& s, SimInputs&) {
                if (sink.isCancelled()) throw CancelledRun{};
                sink.report(0.05 + 0.95 * s.t / tEnd, "движение по времени");
            };
            SimResult res;
            try {
                res = simulate6dof(ac, base, s0, in0, sch.channels.empty() ? nullptr : &sch, &ctl, so);
            } catch (const CancelledRun&) {
                pr.status = Status::Cancelled;
                return pr;
            }
            fill(pr, res);
            if (!res.ok) {
                pr.status = Status::Error;
                pr.messages.push_back(makeMessage(Message::Level::Error, "sim6dof: " + res.note));
            } else if (!res.note.empty()) {
                pr.messages.push_back(makeMessage(Message::Level::Info, "sim6dof: " + res.note));
            }
        } catch (const std::exception& e) {
            pr.status = Status::Error;
            pr.messages.push_back(makeMessage(Message::Level::Error, std::string("sim6dof: ") + e.what()));
        }
        return pr;
    }

private:
    static void fill(PointResult& pr, const SimResult& res) {
        pr.scalars["sim_ok"] = res.ok;
        pr.scalars["sim_hit_ground"] = res.hitGround;
        pr.scalars["sim_evaluations"] = res.evaluations;
        if (res.samples.empty()) return;
        const auto ts = [&](const std::string& name, auto get) {
            Polyline l;
            l.name = "ts:" + name;
            l.points.reserve(res.samples.size());
            for (const auto& smp : res.samples) l.points.push_back({smp.t, get(smp), 0});
            pr.lines.push_back(std::move(l));
        };
        constexpr double r2d = 180.0 / 3.14159265358979323846;
        ts("airspeed_mps", [](const SimSample& s) { return s.airspeed; });
        ts("alpha_deg", [](const SimSample& s) { return s.alphaDeg; });
        ts("beta_deg", [](const SimSample& s) { return s.betaDeg; });
        ts("phi_deg", [](const SimSample& s) { return s.phiDeg; });
        ts("theta_deg", [](const SimSample& s) { return s.thetaDeg; });
        ts("psi_deg", [](const SimSample& s) { return s.psiDeg; });
        ts("height_m", [](const SimSample& s) { return s.height; });
        ts("p_dps", [&](const SimSample& s) { return s.s.omegaBody.x * r2d; });
        ts("q_dps", [&](const SimSample& s) { return s.s.omegaBody.y * r2d; });
        ts("r_dps", [&](const SimSample& s) { return s.s.omegaBody.z * r2d; });
        ts("power_W", [](const SimSample& s) { return s.electricPower; });
        // входы, которые есть в выборках
        const SimSample& s0 = res.samples.front();
        for (const auto& [k, v0] : s0.rpm) {
            static_cast<void>(v0);
            ts("rpm_" + k, [k](const SimSample& s) { auto it = s.rpm.find(k); return it == s.rpm.end() ? 0.0 : it->second; });
        }
        for (const auto& [k, v0] : s0.controlsDeg) {
            static_cast<void>(v0);
            ts("ctl_" + k + "_deg",
               [k](const SimSample& s) { auto it = s.controlsDeg.find(k); return it == s.controlsDeg.end() ? 0.0 : it->second; });
        }
        Polyline traj;
        traj.name = "sim_trajectory";
        for (const auto& smp : res.samples) {
            // оси геометрии (как 3D-вид): x назад = −север, y вправо = восток, z вверх = высота
            traj.points.push_back({-smp.s.posNED.x, smp.s.posNED.y, smp.height});
            traj.scalar.push_back(smp.t);
        }
        pr.lines.push_back(std::move(traj));
        const SimSample& e = res.samples.back();
        pr.scalars["sim_t_end_s"] = e.t;
        pr.scalars["sim_north_end_m"] = e.s.posNED.x;
        pr.scalars["sim_east_end_m"] = e.s.posNED.y;
        pr.scalars["sim_airspeed_end_mps"] = e.airspeed;
        pr.scalars["sim_height_end_m"] = e.height;
        pr.scalars["sim_phi_end_deg"] = e.phiDeg;
        pr.scalars["sim_theta_end_deg"] = e.thetaDeg;
        pr.scalars["sim_psi_end_deg"] = e.psiDeg;
        pr.scalars["sim_power_end_W"] = e.electricPower;
        double hMin = e.height, hMax = e.height, phiMax = 0;
        for (const auto& smp : res.samples) {
            hMin = std::min(hMin, smp.height);
            hMax = std::max(hMax, smp.height);
            phiMax = std::max(phiMax, std::abs(smp.phiDeg));
        }
        pr.scalars["sim_height_min_m"] = hMin;
        pr.scalars["sim_height_max_m"] = hMax;
        pr.scalars["sim_phi_absmax_deg"] = phiMax;
    }
};

}  // namespace

void registerSim6dof(SolverRegistry& reg) {
    reg.add(Sim6dofSolver().info(), [] { return std::make_unique<Sim6dofSolver>(); });
}

}  // namespace vtol::physics
