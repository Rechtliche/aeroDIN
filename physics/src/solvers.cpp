// Решатели физики по контракту (ISolver) и их регистрация.
#include <algorithm>
#include <cmath>
#include <memory>
#include <sstream>

#include "vtol/mass.hpp"
#include "vtol/physics/flutter.hpp"
#include "vtol/physics/loads.hpp"
#include "vtol/physics/noise.hpp"
#include "vtol/physics/performance.hpp"
#include "vtol/physics/oei.hpp"
#include "vtol/physics/ns2d.hpp"
#include "vtol/physics/panel3d.hpp"
#include "vtol/physics/transition.hpp"
#include "vtol/physics/uncertainty.hpp"
#include "vtol/physics/vrs.hpp"
#include "vtol/physics/aero_eval.hpp"
#include "vtol/physics/airfoil2d.hpp"
#include "vtol/physics/polardb.hpp"
#include "vtol/physics/sim6dof.hpp"
#include "vtol/physics/stability.hpp"
#include "vtol/physics/trim.hpp"
#include "vtol/physics/wing_geometry.hpp"
#include "vtol/solver.hpp"

#include "contract_init.hpp"

namespace vtol::physics {

namespace {

const char* kVersion = "0.3.0";

std::map<std::string, double> thresholdsFrom(const std::map<std::string, std::string>& o) {
    std::map<std::string, double> t;
    for (const auto& [k, v] : o)
        if (k.rfind("check.", 0) == 0) {
            try { t[k.substr(6)] = std::stod(v); } catch (...) {}
        }
    return t;
}

void fail(PointResult& pr, Status st, const std::string& text) {
    pr.status = st;
    pr.messages.push_back(makeMessage(Message::Level::Error, text));
}

// ---------------------------------------------------------------------------------------------
class Panel2DSolver final : public ISolver {
public:
    const SolverInfo& info() const override {
        static const SolverInfo i = makeInfo(
            "panel2d", "Профиль 2D (панели + пограничный слой)",
            "Kuethe–Chow, линейные вихри; Твейтс, e^N (Drela–Giles), Хед; вдув δ*; срыв по Кирхгофу", CapAirfoil2D | CapViscous, kVersion,
            std::vector<SolverInfo::Option>{makeOption("surface", "Поверхность", "", "id поверхности, профиль сечения section"),
             makeOption("section", "Сечение", "0", "индекс сечения"),
             makeOption("airfoil", "Профиль", "", "имя NACA вместо поверхности"),
             makeOption("Re", "Re", "", "пусто — по скорости и хорде"),
             makeOption("Mach", "Mach", "", "пусто — по скорости и скорости звука"),
             makeOption("nCrit", "nCrit", "9", "критический N перехода"),
             makeOption("viscous", "Вязкость", "1", "0 — невязкий расчёт"),
             makeOption("panels", "Панелей", "160", "160 — поляры; 400 и больше — точное Cp у носка"),
             makeOption("field", "Поле течения", "1", "1 — невязкое поле Cp и скорости вокруг профиля и линии тока (3D-поля)"),
             makeOption("fieldRadius", "Размер области поля", "1", "радиус области от середины хорды, хорд")});
        return i;
    }
    PointResult solvePoint(const Aircraft& ac, const FlightCondition& fc, const std::map<std::string, std::string>& o,
                           const ProgressSink&) override {
        PointResult pr;
        pr.condition = fc;
        try {
            Airfoil af;
            double chord = 1;
            const std::string sid = optStr(o, "surface", "");
            if (!optStr(o, "airfoil", "").empty()) af.name = optStr(o, "airfoil", "");
            else {
                const LiftingSurface* s = nullptr;
                for (const auto& x : ac.surfaces) if (x.id == sid || (sid.empty() && !s)) s = &x;
                if (!s || s->sections.empty()) { fail(pr, Status::InvalidInput, "panel2d: нет поверхности или профиля"); return pr; }
                const std::size_t k = std::min<std::size_t>(static_cast<std::size_t>(optNum(o, "section", 0)), s->sections.size() - 1);
                af = s->sections[k].airfoil;
                chord = s->sections[k].chord;
            }
            ViscousOptions vo;
            vo.Re = optNum(o, "Re", fc.atm.rho * std::max(fc.airspeed, 1.0) * chord / fc.atm.mu);
            vo.Mach = optNum(o, "Mach", fc.airspeed / fc.atm.a);
            vo.nCrit = optNum(o, "nCrit", 9);
            vo.viscous = optNum(o, "viscous", 1) != 0;
            PanelAirfoil pa(airfoilCoordinates(af, static_cast<int>(optNum(o, "panels", 160))));
            Airfoil2DPoint r = pa.solve(deg2rad(fc.alphaDeg), vo);
            Polar p;
            p.airfoil = af.name; p.Re = vo.Re; p.Mach = vo.Mach; p.nCrit = vo.nCrit;
            p.points.push_back(makePolarPoint(fc.alphaDeg, r.cl, r.cd, r.cm, r.xtrTop, r.xtrBot));
            p.cpX = r.x; p.cp = r.cp;
            pr.polars.push_back(p);
            pr.coeffs.CL = r.cl; pr.coeffs.CD = r.cd; pr.coeffs.Cm = r.cm; pr.coeffs.CDp = r.cd;
            for (auto bit : {Coefficients::kCL, Coefficients::kCD, Coefficients::kCm, Coefficients::kCDp}) pr.coeffs.set(bit);
            pr.scalars["cl_inviscid"] = r.clInviscid;
            pr.scalars["cd_friction"] = r.cdFriction;
            pr.scalars["cd_pressure"] = r.cdPressure;
            pr.scalars["xsep_top"] = r.xsepTop;
            pr.scalars["xsep_bot"] = r.xsepBot;
            pr.scalars["Re"] = vo.Re;
            FieldMesh fm;
            fm.name = "airfoil_cp";
            for (std::size_t i = 0; i < r.x.size(); ++i) fm.points.push_back({r.x[i] * chord, 0, r.y[i] * chord});
            for (int i = 0; i + 1 < static_cast<int>(r.x.size()); ++i) fm.cells.push_back({i, i + 1});
            fm.pointScalars["Cp"] = r.cp;
            pr.fields.push_back(fm);
            if (optNum(o, "field", 1) != 0) {
                // поле невязкого течения (то же панельное решение без пограничного слоя), Cp — с Прандтлем–Глауэртом, как у контура
                FlowFieldOptions fo;
                fo.radius = optNum(o, "fieldRadius", 1);
                const FlowField2D ff = pa.flowField(deg2rad(fc.alphaDeg), fo);
                const double beta = std::sqrt(1 - std::pow(std::clamp(vo.Mach, 0.0, 0.7), 2));
                FieldMesh fl;
                fl.name = "flow_field";
                std::vector<double> cpv, vmag;
                std::vector<Vec3> vv;
                for (std::size_t q = 0; q < ff.pts.size(); ++q) {
                    fl.points.push_back({ff.pts[q].x * chord, 0, ff.pts[q].y * chord});
                    cpv.push_back(ff.cp[q] / beta);
                    vmag.push_back(std::hypot(ff.vel[q].x, ff.vel[q].y));
                    vv.push_back({ff.vel[q].x, 0, ff.vel[q].y});
                }
                const int na = ff.nAround;
                for (int j = 0; j < ff.nRings; ++j)
                    for (int i = 0; i < na; ++i) {
                        if (i + 1 == na && ff.closedTE) continue;   // замкнутая ЗК: последний столбец совпадает с первым
                        const int i1 = (i + 1) % na;
                        fl.cells.push_back({j * na + i, j * na + i1, (j + 1) * na + i1, (j + 1) * na + i});
                    }
                fl.pointScalars["Cp"] = std::move(cpv);
                fl.pointScalars["V/V∞"] = std::move(vmag);
                fl.pointVectors["V/V∞"] = std::move(vv);
                pr.fields.push_back(std::move(fl));
                for (std::size_t l = 0; l < ff.streamlines.size(); ++l) {
                    Polyline pl;
                    pl.name = "streamline";
                    for (std::size_t q = 0; q < ff.streamlines[l].size(); ++q) {
                        pl.points.push_back({ff.streamlines[l][q].x * chord, 0, ff.streamlines[l][q].y * chord});
                        pl.scalar.push_back(ff.streamCp[l][q] / beta);
                    }
                    pr.lines.push_back(std::move(pl));
                }
            }
            if (!r.converged) { pr.status = Status::NotConverged; pr.messages.push_back(makeMessage(Message::Level::Warning, "пограничный слой: нет точки торможения")); }
        } catch (const std::exception& e) {
            fail(pr, Status::Error, std::string("panel2d: ") + e.what());
        }
        return pr;
    }
};

// ---------------------------------------------------------------------------------------------
static const std::vector<SolverInfo::Option>& driveOptions();
static SolverInfo withDrive(SolverInfo i) {
    i.options.insert(i.options.end(), driveOptions().begin(), driveOptions().end());
    return i;
}
static const std::vector<SolverInfo::Option>& driveOptions() {
    static const std::vector<SolverInfo::Option> v{
        makeOption("drive", "Привод", "auto", "auto — модель мотор+ESC+батарея, если у мотора есть R0/I0; eta — КПД; electric — модель"),
        makeOption("escEfficiency", "КПД регулятора", "0.95", "модель electric"),
        makeOption("soc", "Заряд батареи", "1", "0…1, модель electric"),
        makeOption("maxDuty", "Доля напряжения на полном газе", "0.83", "калибровка по стенду Hobbywing"),
        makeOption("batteryMaxCurrent", "Предельный ток батареи, А", "0", "0 — не проверять"),
        makeOption("extraCurrent_A", "Прочие потребители, А", "0", "авионика на той же батарее"),
        makeOption("bladeChordScale", "Множитель хорды лопасти", "1", "чувствительность; калибровка сохраняется"),
        makeOption("bladeCdScale", "Множитель Cd лопасти", "1", "чувствительность мощности винта; поверх калибровки"),
        makeOption("stoppedRotorCd", "Cd остановленного винта", "1.0",
                   "по площади лопастей при потоке вдоль оси (флюгер ≈ 0.05); поток поперёк оси — 0.05")};
    return v;
}

// Общая часть для vlm / llt / coupled / bemt
class AeroSolver final : public ISolver {
public:
    explicit AeroSolver(std::string id) : id_(std::move(id)) {}
    const SolverInfo& info() const override { return infoFor(id_); }
    static const SolverInfo& infoFor(const std::string& id) {
        static const std::vector<SolverInfo::Option> common{
            makeOption("viscous", "Вязкая поправка", "1", "Cl/Cd/Cm полос по вязким полярам (срыв, профильное сопротивление)"),
            makeOption("bodies", "Тела", "1", "фюзеляж и гондолы по теории тонкого тела"),
            makeOption("nSpanWing", "Панелей по размаху (крыло)", "30", ""),
            makeOption("nSpanOther", "Панелей по размаху (прочие)", "16", ""),
            makeOption("nChord", "Панелей по хорде", "8", ""),
            makeOption("derivatives", "Производные устойчивости", "0", "1 — производные, нейтральная точка, запас"),
            makeOption("modes", "Моды движения", "0", "1 — собственные значения (нужны массы)"),
            makeOption("ref", "Точка моментов", "ref", "ref — Aircraft::refPoint, cg — ЦТ по массам"),
            makeOption("dragAreaExtra_m2", "Доп. сопротивление D/q", "0", "м²: шасси, антенны"),
            makeOption("groundEffect", "Влияние земли", "1", "если задана высота над землёй"),
            makeOption("fields", "Поля для 3D", "1", "0 — без сеток Cp и следа (быстрее)"),
            makeOption("vortexCore", "Ядро вихря", "0.05", "радиус ядра в долях хорды: влияние на другие поверхности и тела"),
            makeOption("vlmNormal", "Нормаль панели", "surface",
                       "surface — к средней поверхности (сечения повёрнуты вокруг носка); avl — как в AVL (поворот вокруг присоединённого вихря); spanyz")};
        static const SolverInfo vlm = makeInfo("vlm", "Вихревая решётка (VLM)",
                                    "подковы, Треффц, тела — тонкое тело, вязкая поправка α-коррекцией по полярам",
                                    CapSurface3D | CapBody | CapViscous | CapDerivatives | CapGroundEffect | CapFieldOutput | CapLoads,
                                    kVersion, common);
        static const SolverInfo llt = makeInfo("llt", "Несущая линия (Вайсингер)", "VLM с одной панелью по хорде + вязкая поправка",
                                    CapSurface3D | CapViscous | CapDerivatives | CapGroundEffect | CapLoads, kVersion, common);
        static const SolverInfo bemt = makeInfo("bemt", "Винты (BEMT)",
                                     "кольцевая теория импульсов + элемент лопасти, косой обдув, Прандтль, закрутка",
                                     CapRotor | CapViscous | CapGroundEffect, kVersion,
                                     [] {
                                         std::vector<SolverInfo::Option> v{
                                             makeOption("nPsi", "Точек по азимуту", "24", ""),
                                             makeOption("driveEfficiency", "КПД мотор+регулятор", "0.8", "P_эл = P_вал/η, если привод не по модели")};
                                         v.insert(v.end(), driveOptions().begin(), driveOptions().end());
                                         return v;
                                     }());
        static std::vector<SolverInfo::Option> cpl = [] {
            auto v = common;
            v.push_back(makeOption("slipstream", "Обдув струями", "1", "струи винтов на поверхностях и телах"));
            v.push_back(makeOption("nPsi", "Точек по азимуту", "24", ""));
            v.push_back(makeOption("driveEfficiency", "КПД мотор+регулятор", "0.8", "P_эл = P_вал/η, если привод не по модели"));
            v.insert(v.end(), driveOptions().begin(), driveOptions().end());
            return v;
        }();
        static const SolverInfo coupled = makeInfo("coupled", "Винт + крыло", "BEMT + VLM, струи винтов в набегающем потоке, взаимное влияние роторов",
                                        CapSurface3D | CapRotor | CapBody | CapInteraction | CapViscous | CapDerivatives |
                                            CapGroundEffect | CapFieldOutput | CapLoads,
                                        kVersion, cpl);
        if (id == "llt") return llt;
        if (id == "bemt") return bemt;
        if (id == "coupled") return coupled;
        return vlm;
    }
    PointResult solvePoint(const Aircraft& ac, const FlightCondition& fc, const std::map<std::string, std::string>& o,
                           const ProgressSink& sink) override {
        PointResult pr;
        pr.condition = fc;
        try {
            if (sink.isCancelled()) { pr.status = Status::Cancelled; return pr; }
            EvalOptions eo = evalOptionsFrom(o, id_);
            if (id_ != "bemt" && ac.surfaces.empty() && ac.bodies.empty()) {
                fail(pr, Status::InvalidInput, id_ + ": нет поверхностей");
                return pr;
            }
            AircraftEval ev = evaluateAircraft(ac, fc, eo);
            pr = std::move(ev.pr);
            pr.condition = fc;
            if (sink.isCancelled()) { pr.status = Status::Cancelled; return pr; }
            const auto th = thresholdsFrom(o);
            MassProperties mp;
            if (!ac.masses.empty()) mp = computeMassProperties(ac, fc);
            const MacInfo mac = meanAerodynamicChord(ac);
            const double cref = ac.refChord > 0 ? ac.refChord : mac.mac;
            if (id_ == "bemt") hoverFindings(ac, fc, eo, mp, th, pr);
            if (optNum(o, "derivatives", 0) != 0 && id_ != "bemt" && ev.V > 0.5) {
                sink.report(0.3, "производные устойчивости");
                const Vec3 cg = mp.mass > 0 ? mp.cg : ev.ref;
                StabilityDerivatives d = computeDerivatives(ac, fc, eo, cg, true);
                d.staticMarginMac = cref > 0 ? (d.neutralPointX - cg.x) / cref : 0;
                pr.derivatives = d;
                pr.scalars["Xnp_m"] = d.neutralPointX;
                pr.scalars["static_margin_mac"] = d.staticMarginMac;
                ModesResult modes;
                const bool wantModes = optNum(o, "modes", 0) != 0;
                if (wantModes && mp.mass > 0) {
                    const double S = ac.refArea > 0 ? ac.refArea : mac.area, b = ac.refSpan > 0 ? ac.refSpan : mac.span;
                    modes = computeModes(d, pr.coeffs, mp, ev.V, fc.atm.rho, S, cref, b, deg2rad(fc.alphaDeg));
                    for (const auto* list : {&modes.longitudinal, &modes.lateral})
                        for (const auto& m : *list) {
                            pr.scalars["mode_" + m.name + "_re"] = m.lambda.real();
                            pr.scalars["mode_" + m.name + "_im"] = m.lambda.imag();
                            pr.scalars["mode_" + m.name + "_zeta"] = m.zeta;
                            pr.scalars["mode_" + m.name + "_t2"] = m.timeToDoubleOrHalf;
                        }
                } else if (wantModes) {
                    pr.messages.push_back(makeMessage(Message::Level::Warning, "моды: нет aircraft.masses"));
                }
                stabilityFindings(d, modes.ok ? &modes : nullptr, cg.x, cref, th, pr.findings);
            }
            if (!pr.messages.empty())
                for (const auto& m : pr.messages)
                    if (m.level == Message::Level::Warning && m.text.find("не сошлась") != std::string::npos)
                        pr.status = Status::NotConverged;
        } catch (const std::exception& e) {
            fail(pr, Status::Error, id_ + ": " + e.what());
        }
        return pr;
    }

private:
    static void hoverFindings(const Aircraft& ac, const FlightCondition& fc, const EvalOptions& eo, const MassProperties& mp,
                              const std::map<std::string, double>& th, PointResult& pr) {
        if (mp.mass <= 0 || fc.airspeed > 1.0) return;
        // запас тяги в висении: все включённые роторы на максимальных оборотах
        FlightCondition f = fc;
        std::map<std::string, double> om;
        for (const auto& r : ac.rotors) {
            auto it = f.rotors.find(r.id);
            if (it != f.rotors.end() && !it->second.enabled) continue;
            om[r.id] = rotorOmegaMax(ac, r, fc.atm.a);
            f.rotors[r.id].rpm = om[r.id] * 60 / (2 * kPi);
            f.rotors[r.id].thrustN = 0;
        }
        EvalOptions e2 = eo;
        e2.surfaces = false;
        e2.fields = false;
        AircraftEval ev = evaluateAircraft(ac, f, e2, &om);
        const double Tz = ev.aero.force.z;
        const double ratio = Tz / (mp.mass * 9.80665);
        pr.scalars["hover_T_over_W_max"] = ratio;
        const double lim = th.count("hover_thrust_margin_low") ? th.at("hover_thrust_margin_low") : 1.3;
        if (ratio < lim)
            pr.findings.push_back(makeFinding(DesignFinding::Severity::Warning, "hover_thrust_margin_low", "hover",
                                   "Малый запас тяги в висении (все роторы на максимальных оборотах)", "aircraft", ratio, lim, "",
                                   "винты большего диаметра или шага, моторы с большим Kv или напряжением, снизить массу"));
    }
    std::string id_;
};

// ---------------------------------------------------------------------------------------------
class TrimSolver final : public ISolver {
public:
    const SolverInfo& info() const override {
        static const SolverInfo i = withDrive(makeInfo(
            "trim", "Балансировка (любой режим)",
            "Гаусс–Ньютон минимальной нормы: α, рули, обороты роторов; BEMT + VLM + струи; отказ мотора; коридор перехода",
            CapTrim | CapRotor | CapSurface3D | CapInteraction | CapViscous, kVersion,
            std::vector<SolverInfo::Option>{makeOption("full6", "Все 6 уравнений", "0", "1 — с боковыми (несимметричные схемы, отказ)"),
             makeOption("oei", "Отказ мотора", "0", "1 — проверить баланс при отказе каждого ротора"),
             makeOption("corridor", "Коридор перехода", "0", "1 — перебрать наклон роторов при этой скорости"),
             makeOption("mass", "Масса, кг", "", "если в проекте нет масс"),
             makeOption("freeControls", "Свободные рули", "", "через запятую; пусто — все"),
             makeOption("allocation", "Распределение тяги лишних роторов", "minpower",
                        "minpower — минимум P_эл при тяге ≥ 0; minnorm — шаг минимальной нормы (зависит от начального приближения)"),
             makeOption("allocTol", "Точность распределения по мощности", "1e-3",
                        "доля P: остановка спуска; 1e-4 — без шума по гладким параметрам (σ 0.002 Вт против 0.06…0.2), но примерно вдвое дольше"),
             makeOption("rotorSet", "Работающие роторы", "all",
                        "all — все включённые; auto — при V ≥ 5 м/с набор с наименьшей мощностью (пары вместе, остановленные с сопротивлением stoppedRotorCd); или id через запятую"),
             makeOption("nSpanWing", "Панелей по размаху (крыло)", "16", ""),
             makeOption("nChord", "Панелей по хорде", "4", ""),
             makeOption("nPsi", "Точек по азимуту", "12", ""),
             makeOption("driveEfficiency", "КПД мотор+регулятор", "0.8", "P_эл = P_вал/η, если привод не по модели")}));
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
            if (!oo.count("fields")) oo["fields"] = "0";
            EvalOptions eo = evalOptionsFrom(oo, "trim");
            TrimOptions to;
            to.allocation = optStr(o, "allocation", "minpower") == "minnorm" ? TrimOptions::Allocation::MinNorm
                                                                             : TrimOptions::Allocation::MinPower;
            to.allocTolRel = optNum(o, "allocTol", 1e-3);
            to.full6 = optNum(o, "full6", 0) != 0;
            to.massOverride = optNum(o, "mass", 0);
            std::string fcs = optStr(o, "freeControls", "");
            std::stringstream ss(fcs);
            for (std::string t; std::getline(ss, t, ',');) if (!t.empty()) to.freeControls.push_back(t);
            const RotorSetTrim rs = trimWithRotorSet(ac, fc, eo, to, optStr(o, "rotorSet", "all"));
            const TrimResult& tr = rs.trim;
            pr = tr.eval.pr;
            FlightCondition fcOut = rs.fc;
            fcOut.alphaDeg = tr.alphaDeg;
            for (auto& [k, v] : tr.controlsDeg) fcOut.controlsDeg[k] = v;
            for (auto& [k, v] : tr.rpm) fcOut.rotors[k].rpm = v;
            pr.condition = fcOut;
            pr.scalars["trim_converged"] = tr.converged;
            pr.scalars["trim_feasible"] = tr.feasible;
            pr.scalars["trim_alpha_deg"] = tr.alphaDeg;
            {
                static const char* rn[6] = {"trim_residual_Fx_N", "trim_residual_Fz_N", "trim_residual_My_Nm",
                                            "trim_residual_Fy_N", "trim_residual_Mx_Nm", "trim_residual_Mz_Nm"};
                for (std::size_t i = 0; i < tr.residual.size() && i < 6; ++i) pr.scalars[rn[i]] = tr.residual[i];
            }
            pr.scalars["mass_kg"] = tr.mass.mass;
            pr.scalars["cg_x_m"] = tr.mass.cg.x;
            for (auto& [k, v] : tr.controlsDeg) pr.scalars["trim_" + k + "_deg"] = v;
            for (auto& [k, v] : tr.rpm) pr.scalars["trim_rpm_" + k] = v;
            // набор роторов
            pr.scalars["trim_rotor_sets_tried"] = rs.tried;
            std::string off;
            for (const auto& r : ac.rotors) {
                auto it0 = fc.rotors.find(r.id);
                const bool wasFree = (it0 == fc.rotors.end() || (it0->second.enabled && it0->second.rpm <= 0));
                if (!wasFree) continue;
                const bool on = std::find(rs.used.begin(), rs.used.end(), r.id) != rs.used.end();
                pr.scalars["trim_rotor_on_" + r.id] = on ? 1 : 0;
                if (!on) off += (off.empty() ? "" : ", ") + r.id;
            }
            if (rs.powerAll > 0) pr.scalars["trim_power_all_rotors_W"] = rs.powerAll;
            if (!off.empty())
                pr.messages.push_back(makeMessage(Message::Level::Info, "балансировка: выключены роторы " + off +
                                                  " (набор с наименьшей мощностью из " + std::to_string(rs.tried) + ")"));
            if (rs.powerAll > 0 && rs.powerChosen > 0 && rs.powerAll > 1.15 * rs.powerChosen && !off.empty())
                pr.findings.push_back(makeFinding(DesignFinding::Severity::Info, "cruise_rotor_set_suboptimal", "performance",
                                       "Со всеми роторами мощность на " +
                                           std::to_string(static_cast<int>(std::lround(100 * (rs.powerAll / rs.powerChosen - 1)))) +
                                           " % больше, чем без " + off,
                                       "case:" + fc.label, rs.powerAll / rs.powerChosen - 1, 0.15, "",
                                       "в этом режиме выключать (или флюгировать) " + off + "; проверить сопротивление остановленных винтов"));
            if (!tr.note.empty()) pr.messages.push_back(makeMessage(Message::Level::Info, tr.note));
            if (!tr.converged) pr.status = Status::NotConverged;
            if (!tr.feasible)
                pr.findings.push_back(makeFinding(DesignFinding::Severity::Info, "trim_infeasible", "performance",
                                       "В этой точке нет балансировки в пределах органов управления и оборотов",
                                       "case:" + fc.label, 0, 0, "", "изменить наклон роторов, скорость или центровку"));
            if (sink.isCancelled()) { pr.status = Status::Cancelled; return pr; }
            if (optNum(o, "oei", 0) != 0) oeiCheck(ac, rs.fc, eo, to, pr, sink);
            if (optNum(o, "corridor", 0) != 0) corridorCheck(ac, rs.fc, eo, to, pr, sink);
        } catch (const std::exception& e) {
            fail(pr, Status::Error, std::string("trim: ") + e.what());
        }
        return pr;
    }

private:
    static void oeiCheck(const Aircraft& ac, const FlightCondition& fc, const EvalOptions& eo, TrimOptions to,
                         PointResult& pr, const ProgressSink& sink) {
        to.full6 = true;
        to.freeBank = true;  // несимметричная тяга: боковую силу руля держит крен (без него баланса почти никогда нет)
        to.bankMaxDeg = 5;
        for (const auto& r : ac.rotors) {
            if (sink.isCancelled()) return;
            FlightCondition f = fc;
            f.rotors[r.id].enabled = false;
            TrimResult t = trimAircraft(ac, f, eo, to);
            pr.scalars["oei_" + r.id + "_feasible"] = t.feasible;
            if (!t.feasible)
                pr.findings.push_back(makeFinding(DesignFinding::Severity::Critical, "oei_uncontrollable", "control",
                                       "При отказе ротора " + r.id + " нет баланса сил и моментов", "rotor:" + r.id, 0, 0, "",
                                       "запас тяги и момента рыскания/крена на остальных роторах, векторное управление"));
        }
    }
    static void corridorCheck(const Aircraft& ac, const FlightCondition& fc, const EvalOptions& eo, const TrimOptions& to,
                              PointResult& pr, const ProgressSink& sink) {
        // перебор общего наклона всех наклоняемых роторов (доля хода 0…1)
        int ok = 0;
        double bestPower = 1e30, bestFrac = -1;
        for (int k = 0; k <= 10; ++k) {
            if (sink.isCancelled()) return;
            const double frac = k / 10.0;
            FlightCondition f = fc;
            bool any = false;
            for (const auto& r : ac.rotors) {
                if (r.tiltMaxDeg == r.tiltMinDeg) continue;
                f.rotors[r.id].tiltDeg = r.tiltMinDeg + frac * (r.tiltMaxDeg - r.tiltMinDeg);
                any = true;
            }
            if (!any) return;
            TrimResult t = trimAircraft(ac, f, eo, to);
            const double P = t.eval.electricPower;
            pr.scalars["corridor_tilt" + std::to_string(k * 10) + "pct_feasible"] = t.feasible;
            if (t.feasible) {
                ++ok;
                pr.scalars["corridor_tilt" + std::to_string(k * 10) + "pct_power_W"] = P;
                if (P < bestPower) { bestPower = P; bestFrac = frac; }
            }
            sink.report(0.1 + 0.9 * k / 10.0, "коридор перехода");
        }
        pr.scalars["corridor_feasible_count"] = ok;
        if (bestFrac >= 0) {
            pr.scalars["corridor_best_tilt_fraction"] = bestFrac;
            pr.scalars["corridor_best_power_W"] = bestPower;
        }
        if (ok == 0)
            pr.findings.push_back(makeFinding(DesignFinding::Severity::Critical, "transition_corridor_gap", "performance",
                                   "При этой скорости нет наклона роторов, при котором есть баланс", "case:" + fc.label,
                                   fc.airspeed, 0, "м/с", "увеличить тягу/наклон, площадь крыла или изменить график наклона"));
    }
};

class Analyzer final : public IAirfoilAnalyzer {
public:
    Polar polar(const Airfoil& af, double Re, double Mach, double a0, double a1, double step, double nCrit,
                const ProgressSink& sink) override {
        return impl_.polar(af, Re, Mach, a0, a1, step, nCrit, sink);
    }

private:
    AirfoilAnalyzer impl_;
};

}  // namespace

void registerSolvers(SolverRegistry& reg) {
    reg.setAirfoilAnalyzer(std::make_shared<Analyzer>());
    reg.add(Panel2DSolver().info(), [] { return std::make_unique<Panel2DSolver>(); });
    for (const char* id : {"vlm", "llt", "bemt", "coupled"}) {
        const std::string s = id;
        reg.add(AeroSolver::infoFor(s), [s] { return std::make_unique<AeroSolver>(s); });
    }
    reg.add(TrimSolver().info(), [] { return std::make_unique<TrimSolver>(); });
    registerLoads(reg);  // модуль loads (PR 17, тред ядра)
    registerStructure(reg);  // structure и flutter (балка, фаза E)
    registerNoise(reg);  // модуль noise (тред GUI)
    registerSim6dof(reg);  // движение по времени (для GUI)
    registerPerformance(reg);  // модуль performance (PR 18): до сих пор был только в собственном тесте
    registerUncertainty(reg);  // модуль uncertainty (PR 19): базовые решатели берёт из своего реестра
    registerVrs(reg);          // вихревое кольцо при снижении (фаза C)
    registerOei(reg);          // отказ мотора (фаза C)
    registerTransition(reg);   // переход висение ↔ крейсер (фаза C)
    registerPanel3D(reg);      // тела 3D, панели-источники (CFD, шаг 2)
    registerNs2d(reg);         // Навье–Стокс 2D: цилиндр и каверна (CFD, шаги 8–9)
}

}  // namespace vtol::physics
