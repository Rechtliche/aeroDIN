// Движок ядра: реализация vtol::IEngine.
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <condition_variable>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <set>
#include <sstream>
#include <thread>

#include "vtol/core/avl_io.hpp"
#include "vtol/core/engine_impl.hpp"
#include "vtol/core/project_io.hpp"
#include "vtol/geom/cpu_state.hpp"
#include "vtol/geom/airfoil.hpp"
#include "vtol/geom/pose.hpp"
#include "vtol/geom/vtk_io.hpp"
#include "vtol/geom/vec.hpp"

namespace fs = std::filesystem;

namespace vtol::core {

// ---------------- реестр ----------------
void Registry::add(const SolverInfo& info, SolverFactory factory) {
    std::lock_guard lk(m_);
    for (auto& it : items_)
        if (it.first.id == info.id) { it = {info, std::move(factory)}; return; }  // повторная регистрация заменяет
    items_.push_back({info, std::move(factory)});
}
void Registry::setAirfoilAnalyzer(std::shared_ptr<IAirfoilAnalyzer> a) {
    std::lock_guard lk(m_);
    analyzer_ = std::move(a);
}
std::shared_ptr<IAirfoilAnalyzer> Registry::airfoilAnalyzer() const {
    std::lock_guard lk(m_);
    return analyzer_;
}
std::vector<SolverInfo> Registry::list() const {
    std::lock_guard lk(m_);
    std::vector<SolverInfo> v;
    for (const auto& it : items_) v.push_back(it.first);
    return v;
}
std::unique_ptr<ISolver> Registry::create(const std::string& id) const {
    SolverFactory f;
    {
        std::lock_guard lk(m_);
        for (const auto& it : items_)
            if (it.first.id == id) f = it.second;
    }
    return f ? f() : nullptr;
}
bool Registry::has(const std::string& id) const {
    std::lock_guard lk(m_);
    return std::any_of(items_.begin(), items_.end(), [&](const auto& it) { return it.first.id == id; });
}

// ---------------- серии ----------------
size_t sweepCount(const Sweep& s) {
    if (s.step == 0 || !std::isfinite(s.step)) throw std::runtime_error("серия: шаг step = 0");
    double span = s.to - s.from;
    if (span != 0 && (span > 0) != (s.step > 0)) throw std::runtime_error("серия: знак step не ведёт от from к to");
    double n = std::floor(span / s.step + 1e-9);
    if (n > 100000) throw std::runtime_error("серия: больше 100000 точек");
    return size_t(n) + 1;
}

static void applySweep(FlightCondition& fc, const Sweep& s, double v, const Aircraft& ac) {
    auto forRotors = [&](auto&& f) {
        if (s.target.empty()) {
            for (const auto& r : ac.rotors) f(fc.rotors[r.id]);
        } else {
            bool known = std::any_of(ac.rotors.begin(), ac.rotors.end(), [&](const Rotor& r) { return r.id == s.target; });
            if (!known) throw std::runtime_error("серия: нет ротора \"" + s.target + "\"");
            f(fc.rotors[s.target]);
        }
    };
    char buf[64];
    switch (s.param) {
        case Sweep::Param::Alpha: fc.alphaDeg = v; std::snprintf(buf, sizeof buf, "α=%g°", v); break;
        case Sweep::Param::Beta: fc.betaDeg = v; std::snprintf(buf, sizeof buf, "β=%g°", v); break;
        case Sweep::Param::Airspeed: fc.airspeed = v; std::snprintf(buf, sizeof buf, "V=%g м/с", v); break;
        case Sweep::Param::Tilt: {
            // Только наклоняемые роторы (tiltMin != tiltMax); угол ограничен пределами ротора.
            // Неподвижный ротор (tiltMin == tiltMax) серия не трогает: его наклон задан геометрией.
            bool clamped = false, any = false;
            auto apply = [&](const Rotor& r) {
                const double lo = std::min(r.tiltMinDeg, r.tiltMaxDeg), hi = std::max(r.tiltMinDeg, r.tiltMaxDeg);
                const double t = std::clamp(v, lo, hi);
                if (t != v) clamped = true;
                fc.rotors[r.id].tiltDeg = t;
                any = true;
            };
            auto tiltable = [](const Rotor& r) { return r.tiltMinDeg != r.tiltMaxDeg; };
            if (s.target.empty()) {
                for (const auto& r : ac.rotors)
                    if (tiltable(r)) apply(r);
                if (!any) throw std::runtime_error("серия по наклону: у аппарата нет наклоняемых роторов (tiltMin < tiltMax)");
            } else {
                auto it = std::find_if(ac.rotors.begin(), ac.rotors.end(), [&](const Rotor& r) { return r.id == s.target; });
                if (it == ac.rotors.end()) throw std::runtime_error("серия: нет ротора \"" + s.target + "\"");
                if (!tiltable(*it))
                    throw std::runtime_error("серия по наклону: ротор \"" + s.target + "\" неподвижный (tiltMin = tiltMax = " +
                                             std::to_string(it->tiltMinDeg) + "°)");
                apply(*it);
            }
            std::snprintf(buf, sizeof buf, clamped ? "наклон=%g° (огр. пределами)" : "наклон=%g°", v);
            break;
        }
        case Sweep::Param::Rpm: forRotors([&](RotorState& r) { r.rpm = v; }); std::snprintf(buf, sizeof buf, "n=%g об/мин", v); break;
        case Sweep::Param::Control:
            if (s.target.empty()) throw std::runtime_error("серия по рулю без target");
            fc.controlsDeg[s.target] = v;
            std::snprintf(buf, sizeof buf, "%s=%g°", s.target.c_str(), v);
            break;
        case Sweep::Param::HeightAboveGround: fc.heightAboveGround = v; std::snprintf(buf, sizeof buf, "h=%g м", v); break;
        case Sweep::Param::Altitude:
            fc.altitude = v;
            fc.atm = Atmosphere::isa(v);
            std::snprintf(buf, sizeof buf, "H=%g м", v);
            break;
        case Sweep::Param::Geometry:
            if (s.target.empty()) throw std::runtime_error("серия geometry без target (пути параметра)");
            std::snprintf(buf, sizeof buf, "%.40s=%g", s.target.c_str(), v);
            break;  // сам аппарат меняет expandSweeps
    }
    fc.label += (fc.label.empty() ? "" : ", ") + std::string(buf);
}

Aircraft setAircraftParameter(const Aircraft& ac, const std::string& path, double value) {
    Json j = toJson(ac);
    Json* cur = &j;
    std::string done;
    size_t pos = 0;
    while (pos <= path.size()) {
        size_t e = path.find('/', pos);
        std::string seg = path.substr(pos, e == std::string::npos ? std::string::npos : e - pos);
        pos = e == std::string::npos ? path.size() + 1 : e + 1;
        if (seg.empty()) continue;
        done += (done.empty() ? "" : "/") + seg;
        if (cur->isArray()) {
            auto& arr = cur->asArray();
            Json* found = nullptr;
            bool isIndex = !seg.empty() && std::all_of(seg.begin(), seg.end(), [](char c) { return std::isdigit((unsigned char)c); });
            if (isIndex) {
                size_t i = std::stoul(seg);
                if (i < arr.size()) found = &arr[i];
            } else {
                for (auto& el : arr)
                    if (el.isObject() && (el.value("id", "") == seg || el.value("name", "") == seg)) { found = &el; break; }
            }
            if (!found) throw std::runtime_error("параметр \"" + path + "\": нет элемента \"" + done + "\"");
            cur = found;
        } else if (cur->isObject()) {
            if (!cur->contains(seg)) throw std::runtime_error("параметр \"" + path + "\": нет поля \"" + done + "\"");
            cur = &(*cur)[seg];
        } else {
            throw std::runtime_error("параметр \"" + path + "\": \"" + done + "\" — не объект и не массив");
        }
    }
    if (!cur->isNumber()) throw std::runtime_error("параметр \"" + path + "\": значение не число (вектор задаётся индексом: .../leadingEdge/1)");
    *cur = Json(value);
    return aircraftFromJson(j);
}

std::vector<SweepPoint> expandSweeps(const RunCase& rc, const Aircraft& ac) {
    if (rc.sweeps.size() > 2) throw std::runtime_error("серий больше двух (контракт допускает 0–2)");
    std::vector<SweepPoint> out;
    if (rc.sweeps.empty()) {
        out.push_back({rc.base, nullptr});
        return out;
    }
    const Sweep& s0 = rc.sweeps[0];
    size_t n0 = sweepCount(s0);
    size_t n1 = rc.sweeps.size() > 1 ? sweepCount(rc.sweeps[1]) : 1;
    for (size_t i = 0; i < n0; ++i)
        for (size_t k = 0; k < n1; ++k) {
            SweepPoint sp{rc.base, nullptr};
            Aircraft geo;
            bool changed = false;
            for (size_t w = 0; w < rc.sweeps.size(); ++w) {
                const Sweep& s = rc.sweeps[w];
                double v = s.from + s.step * double(w == 0 ? i : k);
                applySweep(sp.condition, s, v, ac);
                if (s.param == Sweep::Param::Geometry) {
                    geo = setAircraftParameter(changed ? geo : ac, s.target, v);
                    changed = true;
                }
            }
            if (changed) sp.aircraft = std::make_shared<const Aircraft>(std::move(geo));
            out.push_back(std::move(sp));
        }
    return out;
}

// ---------------- массы (запасной вариант) ----------------
static void macOf(const LiftingSurface& s, double& cMac, double& xLeMac) {
    double A = 0, C2 = 0, XC = 0;
    for (size_t i = 0; i + 1 < s.sections.size(); ++i) {
        const auto &a = s.sections[i], &b = s.sections[i + 1];
        double len = std::hypot(b.leadingEdge.y - a.leadingEdge.y, b.leadingEdge.z - a.leadingEdge.z);
        const int n = 64;
        for (int k = 0; k < n; ++k) {
            double t = (k + 0.5) / n;
            double c = a.chord + (b.chord - a.chord) * t;
            double x = a.leadingEdge.x + (b.leadingEdge.x - a.leadingEdge.x) * t;
            double dy = len / n;
            A += c * dy; C2 += c * c * dy; XC += x * c * dy;
        }
    }
    cMac = A > 0 ? C2 / A : 0;
    xLeMac = A > 0 ? XC / A : 0;
}

MassProperties simpleMassProperties(const Aircraft& ac, const FlightCondition& fc) {
    using namespace vtol::geom;
    struct P { double m; Vec3 r; Mat3 I; };
    std::vector<P> pts;
    MassProperties mp;
    for (const auto& it : ac.masses) {
        Vec3 r = it.position;
        Mat3 Iown = it.inertiaOwn ? *it.inertiaOwn : Mat3{};
        if (!it.attachedTo.empty()) {
            if (it.attachedTo.rfind("gear:", 0) == 0) {
                double px, py, pz, ax, ay, az;
                if (std::sscanf(it.attachedTo.c_str(), "gear:%lf,%lf,%lf:%lf,%lf,%lf", &px, &py, &pz, &ax, &ay, &az) == 6) {
                    auto g = fc.controlsDeg.find("gear");
                    if (g != fc.controlsDeg.end()) {
                        Transform T = Transform::aboutPivot({px, py, pz}, {ax, ay, az}, deg2rad(g->second));
                        r = T.apply(r);
                        Iown = mul(mul(T.R, Iown), transpose(T.R));  // собственный тензор поворачивается вместе со стойкой
                    }
                }
            } else if (it.attachedTo.rfind("surface:", 0) == 0) {
                std::string sid = it.attachedTo.substr(8);
                for (const auto& sf : ac.surfaces)
                    if (sf.id == sid && sf.tilt) {
                        Transform T = geom::surfacePose(sf, fc);
                        r = T.apply(r);
                        Iown = mul(mul(T.R, Iown), transpose(T.R));
                    }
            } else {
                // "rotor:<id>"; голый id — совместимость с v0.1
                std::string rid = it.attachedTo.rfind("rotor:", 0) == 0 ? it.attachedTo.substr(6) : it.attachedTo;
                for (const auto& rot : ac.rotors)
                    if (rot.id == rid) {
                        Transform T = geom::rotorTransform(rot, fc);  // угол ограничен tiltMin..Max, как в bodyPose
                        r = T.apply(r);
                        Iown = mul(mul(T.R, Iown), transpose(T.R));
                    }
            }
        }
        double m = it.mass * std::max(0, it.count);
        Mat3 Ic = Iown;
        for (auto& row : Ic) for (auto& x : row) x *= std::max(0, it.count);
        pts.push_back({m, r, Ic});
        mp.massByGroup[it.group.empty() ? "other" : it.group] += m;
    }
    double M = 0;
    Vec3 S;
    for (const auto& p : pts) { M += p.m; S += p.r * p.m; }
    mp.mass = M;
    mp.cg = M > 0 ? S / M : Vec3{};
    Mat3 I{};
    for (const auto& p : pts) {
        Vec3 d = p.r - mp.cg;
        double dd = d.dot(d);
        double dv[3] = {d.x, d.y, d.z};
        for (int i = 0; i < 3; ++i)
            for (int k = 0; k < 3; ++k) I[i][k] += p.I[i][k] + p.m * ((i == k ? dd : 0) - dv[i] * dv[k]);
    }
    mp.inertia = I;
    // САХ — первой поверхности с ролью Wing, иначе первой поверхности
    const LiftingSurface* ws = nullptr;
    for (const auto& s : ac.surfaces)
        if (s.role == SurfaceRole::Wing) { ws = &s; break; }
    if (!ws && !ac.surfaces.empty()) ws = &ac.surfaces.front();
    if (ws) {
        double c, x;
        macOf(*ws, c, x);
        if (c > 0) mp.cgPercentMac = (mp.cg.x - x) / c * 100.0;
    }
    return mp;
}

// ---------------- CSV ----------------
static std::string fmt(double v) {
    if (!std::isfinite(v)) return "";
    char b[32];
    std::snprintf(b, sizeof b, "%.8g", v);
    return b;
}
static std::string csvQuote(const std::string& s) {
    if (s.find_first_of(",\"\n") == std::string::npos) return s;
    std::string o = "\"";
    for (char c : s) { if (c == '"') o += '"'; o += c; }
    return o + "\"";
}

namespace {
struct CsvPlan {
    std::vector<std::string> ctrls, rotorCmd, rotorRes, scalars;
    bool deriv = false;
};
CsvPlan plan(const CaseResult& r) {
    std::set<std::string> c, rc, rr, sc;
    CsvPlan p;
    for (const auto& pt : r.points) {
        for (const auto& [k, v] : pt.condition.controlsDeg) c.insert(k);
        for (const auto& [k, v] : pt.condition.rotors) rc.insert(k);
        for (const auto& x : pt.rotors) rr.insert(x.rotorId);
        for (const auto& [k, v] : pt.scalars) sc.insert(k);
        if (pt.derivatives) p.deriv = true;
    }
    p.ctrls.assign(c.begin(), c.end());
    p.rotorCmd.assign(rc.begin(), rc.end());
    p.rotorRes.assign(rr.begin(), rr.end());
    p.scalars.assign(sc.begin(), sc.end());
    return p;
}
const char* statusText(Status s) {
    switch (s) {
        case Status::Ok: return "ok";
        case Status::NotConverged: return "not_converged";
        case Status::InvalidInput: return "invalid_input";
        case Status::Unsupported: return "unsupported";
        case Status::Cancelled: return "cancelled";
        case Status::Error: return "error";
    }
    return "error";
}
}  // namespace

std::vector<std::string> csvHeader(const CaseResult& r) {
    CsvPlan p = plan(r);
    std::vector<std::string> h{"point", "label", "status", "V_ms", "alpha_deg", "beta_deg", "altitude_m", "h_ground_m",
                               "p_rads", "q_rads", "r_rads"};
    for (const auto& k : p.ctrls) h.push_back("ctrl_" + k + "_deg");
    for (const auto& k : p.rotorCmd) { h.push_back("tilt_" + k + "_deg"); h.push_back("rpmcmd_" + k); h.push_back("on_" + k); }
    for (const char* k : {"CL", "CD", "CY", "Cl", "Cm", "Cn", "CDi", "CDp"}) h.push_back(k);
    for (const char* k : {"Fx_N", "Fy_N", "Fz_N", "Mx_Nm", "My_Nm", "Mz_Nm"}) h.push_back(k);
    if (p.deriv)
        for (const char* k : {"CLa_rad", "CYb_rad", "Clb_rad", "Cma_rad", "Cnb_rad", "CLq", "Cmq", "Clp", "Cnr", "Clr", "Cnp", "Xnp_m", "SM_mac"})
            h.push_back(k);
    for (const auto& k : p.rotorRes)
        for (const char* f : {"_rpm", "_T_N", "_Q_Nm", "_P_W", "_eta", "_FM", "_CT", "_CP", "_J", "_tipMach", "_Vslip_ms"})
            h.push_back(k + f);
    for (const auto& k : p.scalars) h.push_back(k);
    return h;
}

std::vector<std::vector<std::string>> csvRows(const CaseResult& r) {
    CsvPlan p = plan(r);
    std::vector<std::vector<std::string>> rows;
    for (size_t i = 0; i < r.points.size(); ++i) {
        const auto& pt = r.points[i];
        const auto& c = pt.condition;
        std::vector<std::string> row{std::to_string(i), c.label, statusText(pt.status), fmt(c.airspeed), fmt(c.alphaDeg),
                                     fmt(c.betaDeg), fmt(c.altitude), c.heightAboveGround < 0 ? "" : fmt(c.heightAboveGround),
                                     fmt(c.omega.x), fmt(c.omega.y), fmt(c.omega.z)};
        for (const auto& k : p.ctrls) { auto it = c.controlsDeg.find(k); row.push_back(it == c.controlsDeg.end() ? "" : fmt(it->second)); }
        for (const auto& k : p.rotorCmd) {
            auto it = c.rotors.find(k);
            if (it == c.rotors.end()) { row.insert(row.end(), {"", "", ""}); continue; }
            row.push_back(fmt(it->second.tiltDeg));
            row.push_back(fmt(it->second.rpm));
            row.push_back(it->second.enabled ? "1" : "0");
        }
        const auto& k = pt.coeffs;
        for (double v : {k.CL, k.CD, k.CY, k.Cl, k.Cm, k.Cn, k.CDi, k.CDp}) row.push_back(fmt(v));
        for (double v : {pt.total.force.x, pt.total.force.y, pt.total.force.z, pt.total.moment.x, pt.total.moment.y, pt.total.moment.z})
            row.push_back(fmt(v));
        if (p.deriv) {
            if (pt.derivatives) {
                const auto& d = *pt.derivatives;
                for (double v : {d.CLa, d.CYb, d.Clb, d.Cma, d.Cnb, d.CLq, d.Cmq, d.Clp, d.Cnr, d.Clr, d.Cnp, d.neutralPointX, d.staticMarginMac})
                    row.push_back(fmt(v));
            } else {
                row.insert(row.end(), 13, "");
            }
        }
        for (const auto& id : p.rotorRes) {
            auto it = std::find_if(pt.rotors.begin(), pt.rotors.end(), [&](const RotorResult& x) { return x.rotorId == id; });
            if (it == pt.rotors.end()) { row.insert(row.end(), 11, ""); continue; }
            for (double v : {it->rpm, it->thrust, it->torque, it->power, it->efficiency, it->figureOfMerit, it->CT, it->CP,
                             it->advanceRatio, it->tipMach, it->slipstreamVelocity})
                row.push_back(fmt(v));
        }
        for (const auto& s : p.scalars) { auto it = pt.scalars.find(s); row.push_back(it == pt.scalars.end() ? "" : fmt(it->second)); }
        rows.push_back(std::move(row));
    }
    return rows;
}

static void writeCsv(const std::string& path, const std::vector<std::string>& h, const std::vector<std::vector<std::string>>& rows) {
    std::ofstream f(path, std::ios::binary);
    if (!f) throw std::runtime_error("CSV: не удалось записать " + path);
    for (size_t i = 0; i < h.size(); ++i) f << (i ? "," : "") << csvQuote(h[i]);
    f << "\n";
    for (const auto& r : rows) {
        for (size_t i = 0; i < r.size(); ++i) f << (i ? "," : "") << csvQuote(r[i]);
        f << "\n";
    }
}

// ---------------- замечания ----------------
static int sevRank(DesignFinding::Severity s) { return int(s); }

// Слить замечание в список: без дублей по code+where; остаётся более тяжёлое, при равной
// тяжести — с бо́льшим отклонением |value − threshold|.
static void mergeFinding(std::vector<DesignFinding>& out, const DesignFinding& f) {
    for (auto& g : out)
        if (g.code == f.code && g.where == f.where) {
            bool worse = sevRank(f.severity) > sevRank(g.severity) ||
                         (f.severity == g.severity && std::fabs(f.value - f.threshold) > std::fabs(g.value - g.threshold));
            if (worse) g = f;
            return;
        }
    out.push_back(f);
}
static void sortFindings(std::vector<DesignFinding>& v) {
    std::stable_sort(v.begin(), v.end(), [](const DesignFinding& a, const DesignFinding& b) {
        if (a.severity != b.severity) return sevRank(a.severity) > sevRank(b.severity);
        if (a.category != b.category) return a.category < b.category;
        return a.code < b.code;
    });
}

std::vector<DesignFinding> reviewFindings(const Aircraft& ac, const std::vector<CaseResult>& results, const DesignChecks& chk) {
    (void)ac;
    std::vector<DesignFinding> out;
    for (const auto& r : results) {
        std::string where = "case:" + r.caseId;
        for (auto f : r.findings) {
            if (f.where.empty()) f.where = where;
            mergeFinding(out, f);
        }
        for (const auto& p : r.points) {
            for (auto f : p.findings) {
                if (f.where.empty()) f.where = where;
                mergeFinding(out, f);
            }
            if (p.status != Status::Ok || !p.derivatives) continue;
            const auto& d = *p.derivatives;
            if (d.neutralPointX != 0 || d.staticMarginMac != 0) {
                DesignFinding f;
                f.category = "stability";
                f.where = where;
                f.value = d.staticMarginMac;
                f.threshold = chk.staticMarginMin;
                f.unit = "доля САХ";
                if (d.staticMarginMac < 0) {
                    f.severity = DesignFinding::Severity::Critical;
                    f.code = "static_margin_negative";
                    f.threshold = 0;
                    f.text = "Аппарат статически неустойчив по тангажу: нейтральная точка впереди центра тяжести (" + p.condition.label + ").";
                    f.suggestion = "Сместить ЦТ вперёд, увеличить площадь или плечо горизонтального оперения.";
                    mergeFinding(out, f);
                } else if (d.staticMarginMac < chk.staticMarginMin) {
                    f.severity = DesignFinding::Severity::Warning;
                    f.code = "static_margin_low";
                    f.text = "Малый запас статической устойчивости по тангажу (" + p.condition.label + ").";
                    f.suggestion = "Сместить ЦТ вперёд или увеличить оперение.";
                    mergeFinding(out, f);
                }
            }
            if (d.Cnb < 0) {
                DesignFinding f;
                f.severity = DesignFinding::Severity::Critical;
                f.code = "cnb_negative";
                f.category = "stability";
                f.where = where;
                f.value = d.Cnb;
                f.threshold = 0;
                f.unit = "1/рад";
                f.text = "Путевая неустойчивость: Cnβ < 0 (" + p.condition.label + ").";
                f.suggestion = "Увеличить площадь вертикального оперения (или развал V-оперения) либо плечо.";
                mergeFinding(out, f);
            }
        }
    }
    sortFindings(out);
    return out;
}

void writeFindingsCsv(const std::vector<DesignFinding>& fs, const std::string& path) {
    std::vector<std::string> h{"severity", "code", "category", "where", "value", "threshold", "unit", "text", "suggestion"};
    std::vector<std::vector<std::string>> rows;
    for (const auto& f : fs) {
        const char* sv = f.severity == DesignFinding::Severity::Critical ? "Critical"
                         : f.severity == DesignFinding::Severity::Warning ? "Warning" : "Info";
        rows.push_back({sv, f.code, f.category, f.where, fmt(f.value), fmt(f.threshold), f.unit, f.text, f.suggestion});
    }
    writeCsv(path, h, rows);
}

// ---------------- движок ----------------
namespace {

std::string lower(std::string s) {
    for (auto& c : s) c = char(std::tolower((unsigned char)c));
    return s;
}

class Engine final : public IEngine {
public:
    explicit Engine(std::shared_ptr<Registry> reg) : reg_(std::move(reg)) {}
    ~Engine() override {
        std::vector<std::shared_ptr<Job>> jobs;
        {
            std::lock_guard lk(jobsMu_);
            for (auto& [id, j] : jobs_) jobs.push_back(j);
        }
        for (auto& j : jobs) j->cancel = true;
        for (auto& j : jobs)
            if (j->th.joinable()) j->th.join();
    }

    Project loadProject(const std::string& path) override {
        ProjectDocument d = loadProjectDocument(path);
        std::lock_guard lk(docsMu_);
        docs_[d.project.path] = d.doc;
        // Пороги проверок — из последнего открытого проекта (designChecks), иначе по умолчанию
        checks_ = DesignChecks{};
        if (const Json* c = d.doc.find("designChecks"); c && c->isObject()) {
            checks_.staticMarginMin = c->value("staticMarginMin", checks_.staticMarginMin);
            checks_.stallMarginFrac = c->value("stallMarginFrac", checks_.stallMarginFrac);
            checks_.hoverThrustMarginMin = c->value("hoverThrustMarginMin", checks_.hoverThrustMarginMin);
        }
        return d.project;
    }

    void saveProject(const Project& p, const std::string& path) override {
        Json orig;
        std::string abs = fs::absolute(fs::path(path)).generic_string();
        {
            std::lock_guard lk(docsMu_);
            if (auto it = docs_.find(abs); it != docs_.end()) orig = it->second;
            else if (auto it2 = docs_.find(p.path); it2 != docs_.end()) orig = it2->second;
        }
        if (orig.isNull() && fs::exists(path)) {
            try { orig = Json::loadFile(path); } catch (...) {}
        }
        saveProjectDocument(p, path, orig);
        if (!p.results.empty()) {
            std::string rd = resultsDir(path);
            for (const auto& r : p.results)
                if (!r.findings.empty())
                    writeFindingsCsv(r.findings, (fs::path(rd) / safe(r.caseId) / "findings.csv").string());
            writeFindingsCsv(reviewDesign(p.aircraft, p.results), (fs::path(rd) / "findings.csv").string());
        }
        std::lock_guard lk(docsMu_);
        docs_[abs] = Json::loadFile(path);
    }

    Aircraft importGeometry(const std::string& path) override {
        std::string l = lower(path);
        auto ends = [&](const std::string& e) { return l.size() >= e.size() && l.compare(l.size() - e.size(), e.size(), e) == 0; };
        if (!fs::exists(path)) throw std::runtime_error("Импорт: файл не найден: " + path);
        if (ends(".avl")) return readAvl(path).aircraft;
        if (ends(".json")) return loadProject(path).aircraft;
        if (ends(".stl")) {
            Aircraft ac;
            ac.name = fs::path(path).stem().string();
            Body b;
            b.id = ac.name;
            b.meshFile = fs::absolute(fs::path(path)).generic_string();
            ac.bodies.push_back(b);  // станции не строятся: STL целого аппарата включает крыло
            return ac;
        }
        throw std::runtime_error("Импорт: формат не поддержан (нужен .avl, .stl или .vtol.json): " + path);
    }

    std::vector<std::string> validate(const Aircraft& ac) const override {
        std::vector<std::string> e;
        if (!(ac.refArea > 0)) e.push_back("refArea должна быть > 0");
        if (!(ac.refChord > 0)) e.push_back("refChord должна быть > 0");
        if (!(ac.refSpan > 0)) e.push_back("refSpan должен быть > 0");
        std::set<std::string> ids;
        auto uniq = [&](const std::string& kind, const std::string& id) {
            if (id.empty()) e.push_back(kind + ": пустой id");
            else if (!ids.insert(kind + ":" + id).second) e.push_back(kind + " \"" + id + "\": повторяющийся id");
        };
        for (const auto& s : ac.surfaces) {
            uniq("поверхность", s.id);
            if (s.sections.size() < 2) e.push_back("поверхность \"" + s.id + "\": нужно не меньше двух сечений");
            for (size_t i = 0; i < s.sections.size(); ++i) {
                const auto& sec = s.sections[i];
                std::string w = "поверхность \"" + s.id + "\", сечение " + std::to_string(i) + ": ";
                if (!(sec.chord > 0)) e.push_back(w + "хорда должна быть > 0");
                if (sec.airfoil.xy.empty()) {
                    try { geom::AirfoilShape::fromNacaDesignation(sec.airfoil.name, 40); }
                    catch (const std::exception&) { e.push_back(w + "профиль \"" + sec.airfoil.name + "\" не NACA и без точек xy"); }
                } else if (sec.airfoil.xy.size() < 5) {
                    e.push_back(w + "у профиля меньше 5 точек");
                }
                for (size_t k = 0; k < sec.airfoil.polars.size(); ++k) {
                    const auto& pk = sec.airfoil.polars[k];
                    std::string pw = w + "поляра " + std::to_string(k) + (pk.file.empty() ? "" : " (" + pk.file + ")") + ": ";
                    if (pk.rows.size() < 2) e.push_back(pw + "меньше 2 строк");
                    if (!(pk.Re > 0)) e.push_back(pw + "Re не задан — решатель не сможет выбрать поляру по Re");
                    for (size_t m = 0; m < k; ++m) {
                        const auto& pm = sec.airfoil.polars[m];
                        if (std::fabs(pm.Re - pk.Re) <= 1e-6 * std::max(1.0, pk.Re) && std::fabs(pm.Mach - pk.Mach) < 1e-6)
                            e.push_back(pw + "те же Re и Mach, что у поляры " + std::to_string(m) + " — неоднозначно");
                    }
                }
                if (i > 0) {
                    const auto& a = s.sections[i - 1].leadingEdge;
                    if (std::hypot(sec.leadingEdge.y - a.y, sec.leadingEdge.z - a.z) < 1e-9)
                        e.push_back(w + "совпадает по y-z с предыдущим (нулевой размах сегмента)");
                }
            }
            if (s.tilt && s.tilt->axis.norm() < 1e-9) e.push_back("поверхность \"" + s.id + "\": нулевая ось поворота tilt");
            if (s.tilt && s.tilt->controlName.empty()) e.push_back("поверхность \"" + s.id + "\": у tilt нет controlName — угол не задать");
            for (const auto& c : s.controls) {
                std::string w = "поверхность \"" + s.id + "\", руль \"" + c.name + "\": ";
                if (c.name.empty()) e.push_back(w + "пустое имя");
                if (!(c.hingeChordFrac >= 0 && c.hingeChordFrac < 1)) e.push_back(w + "hingeChordFrac вне [0, 1) (0 — цельноповоротная)");
                if (!(c.etaStart >= 0 && c.etaEnd <= 1 && c.etaStart < c.etaEnd)) e.push_back(w + "неверный диапазон eta");
                if (c.minDeg > c.maxDeg) e.push_back(w + "minDeg > maxDeg");
                if (c.gainSym == 0 && c.gainAnti == 0) e.push_back(w + "gainSym и gainAnti равны 0 — руль не отклоняется");
            }
        }
        for (const auto& b : ac.bodies) {
            uniq("тело", b.id);
            if (b.stations.empty() && b.meshFile.empty()) e.push_back("тело \"" + b.id + "\": нет ни станций, ни meshFile");
            if (!b.meshFile.empty() && !fs::exists(b.meshFile)) e.push_back("тело \"" + b.id + "\": файл сетки не найден: " + b.meshFile);
            if (!b.tiltWithRotor.empty() &&
                std::none_of(ac.rotors.begin(), ac.rotors.end(), [&](const Rotor& r) { return r.id == b.tiltWithRotor; }))
                e.push_back("тело \"" + b.id + "\": tiltWithRotor \"" + b.tiltWithRotor + "\" — нет такого ротора");
            if (b.tilt && b.tilt->axis.norm() < 1e-9) e.push_back("тело \"" + b.id + "\": нулевая ось поворота tilt");
            if (b.shape == SectionShape::SuperEllipse && !(b.superEllipseExponent >= 1))
                e.push_back("тело \"" + b.id + "\": superEllipseExponent должен быть >= 1");
            for (size_t i = 1; i < b.stations.size(); ++i)
                if (b.stations[i].x < b.stations[i - 1].x) { e.push_back("тело \"" + b.id + "\": станции не по возрастанию x"); break; }
            for (const auto& s : b.stations)
                if (s.zTop < s.zBottom || s.halfWidth < 0) { e.push_back("тело \"" + b.id + "\": станция x=" + fmt(s.x) + " с отрицательной высотой/шириной"); break; }
        }
        std::set<std::string> motors;
        for (const auto& m : ac.motors) { uniq("мотор", m.id); motors.insert(m.id); }
        for (const auto& r : ac.rotors) {
            uniq("ротор", r.id);
            std::string w = "ротор \"" + r.id + "\": ";
            if (!(r.diameter > 0)) e.push_back(w + "диаметр должен быть > 0");
            if (r.blades < 2) e.push_back(w + "лопастей меньше двух");
            if (r.spin != 1 && r.spin != -1) e.push_back(w + "spin должен быть +1 или −1");
            if (r.tiltAxis.norm() < 1e-9) e.push_back(w + "нулевая ось наклона");
            if (r.thrustAxisCruise.norm() < 1e-9) e.push_back(w + "нулевая ось тяги");
            if (r.tiltMinDeg > r.tiltMaxDeg) e.push_back(w + "tiltMinDeg > tiltMaxDeg");
            if (r.blade.empty() && !(r.pitchInch > 0)) e.push_back(w + "нет ни распределения лопасти, ни шага pitchInch");
            for (size_t i = 1; i < r.blade.size(); ++i)
                if (r.blade[i].rR <= r.blade[i - 1].rR) { e.push_back(w + "станции лопасти не по возрастанию r/R"); break; }
            if (r.ducted && !(r.ductChord > 0)) e.push_back(w + "ducted, но ductChord не задан");
            if (!r.coaxialWith.empty()) {
                if (r.coaxialWith == r.id) e.push_back(w + "coaxialWith указывает сам на себя");
                else if (std::none_of(ac.rotors.begin(), ac.rotors.end(), [&](const Rotor& q) { return q.id == r.coaxialWith; }))
                    e.push_back(w + "coaxialWith \"" + r.coaxialWith + "\" — нет такого ротора");
            }
            if (!r.motorId.empty() && !motors.count(r.motorId)) e.push_back(w + "мотор \"" + r.motorId + "\" не описан в motors");
            if (!r.mountedOn.empty() &&
                std::none_of(ac.surfaces.begin(), ac.surfaces.end(), [&](const LiftingSurface& q) { return q.id == r.mountedOn; }))
                e.push_back(w + "mountedOn \"" + r.mountedOn + "\" — нет такой поверхности");
            if (r.mountedSide < -1 || r.mountedSide > 1) e.push_back(w + "mountedSide должен быть −1, 0 или +1");
            if (!(r.inertiaKgM2 >= 0)) e.push_back(w + "inertiaKgM2 должен быть ≥ 0");
        }
        // Силовой набор (v0.8)
        std::set<std::string> matIds;
        for (const auto& m : ac.materials) {
            std::string w = "материал \"" + m.id + "\": ";
            if (m.id.empty()) e.push_back("материал: пустой id");
            else if (!matIds.insert(m.id).second) e.push_back(w + "повторяющийся id");
            if (!(m.E > 0)) e.push_back(w + "E должен быть > 0");
            if (!(m.G > 0)) e.push_back(w + "G должен быть > 0");
            if (!(m.density >= 0)) e.push_back(w + "density должна быть ≥ 0");
            if (!(m.allowBending >= 0) || !(m.allowShear >= 0)) e.push_back(w + "допускаемые напряжения должны быть ≥ 0");
        }
        for (const auto& s : ac.surfaces) {
            if (!s.structure) continue;
            if (!(s.structure->elasticAxisXc < 1)) e.push_back("поверхность \"" + s.id + "\": elasticAxisXc должна быть < 1");
            for (size_t i = 0; i < s.structure->members.size(); ++i) {
                const auto& m = s.structure->members[i];
                std::string w = "поверхность \"" + s.id + "\", элемент набора " + std::to_string(i) +
                                (m.name.empty() ? "" : " (" + m.name + ")") + ": ";
                using K = StructuralMember::Kind;
                if (m.kind != K::Explicit) {
                    if (m.material.empty()) e.push_back(w + "material не задан");
                    else if (!matIds.count(m.material)) e.push_back(w + "material \"" + m.material + "\" — нет такого материала");
                }
                if (!(m.sStart >= 0 && m.sStart < m.sEnd)) e.push_back(w + "нужно 0 ≤ sStart < sEnd");
                if (!(m.xc >= 0 && m.xc <= 1)) e.push_back(w + "xc должна быть в [0, 1]");
                if (m.kind == K::Tube) {
                    if (!(m.outerDiameter > 0)) e.push_back(w + "outerDiameter должен быть > 0");
                    if (!(m.wall > 0 && 2 * m.wall <= m.outerDiameter)) e.push_back(w + "нужно 0 < wall ≤ outerDiameter/2");
                } else if (m.kind == K::RectTube) {
                    if (!(m.width > 0 && m.height > 0)) e.push_back(w + "width и height должны быть > 0");
                    if (!(m.wall > 0 && 2 * m.wall <= std::min(m.width, m.height))) e.push_back(w + "нужно 0 < wall ≤ min(width, height)/2");
                } else if (m.kind == K::Skin) {
                    if (!(m.wall > 0)) e.push_back(w + "wall должна быть > 0");
                    if (!(m.xcFront >= 0 && m.xcFront < m.xcRear && m.xcRear <= 1)) e.push_back(w + "нужно 0 ≤ xcFront < xcRear ≤ 1");
                } else {
                    if (m.bending && !(m.EI > 0)) e.push_back(w + "EI должна быть > 0 (bending)");
                    if (m.torsion && !(m.GJ > 0)) e.push_back(w + "GJ должна быть > 0 (torsion)");
                    if (!(m.EIchord >= 0 && m.massPerLength >= 0 && m.inertiaPerLength >= 0))
                        e.push_back(w + "EIchord, massPerLength, inertiaPerLength должны быть ≥ 0");
                }
            }
        }
        for (const auto& m : ac.masses) {
            if (m.mass < 0) e.push_back("масса \"" + m.name + "\": отрицательная");
            if (m.count < 0) e.push_back("масса \"" + m.name + "\": count < 0");
            if (m.attachedTo.empty() || m.attachedTo.rfind("gear:", 0) == 0) continue;
            if (m.attachedTo.rfind("surface:", 0) == 0) {
                std::string sid = m.attachedTo.substr(8);
                if (std::none_of(ac.surfaces.begin(), ac.surfaces.end(), [&](const LiftingSurface& s) { return s.id == sid; }))
                    e.push_back("масса \"" + m.name + "\": attachedTo \"" + m.attachedTo + "\" — нет такой поверхности");
            } else {
                std::string rid = m.attachedTo.rfind("rotor:", 0) == 0 ? m.attachedTo.substr(6) : m.attachedTo;
                if (std::none_of(ac.rotors.begin(), ac.rotors.end(), [&](const Rotor& r) { return r.id == rid; }))
                    e.push_back("масса \"" + m.name + "\": attachedTo \"" + m.attachedTo + "\" — нет такого ротора");
            }
        }
        return e;
    }

    std::vector<SolverInfo> solvers() const override { return reg_->list(); }

    MassProperties massProperties(const Aircraft& ac, const FlightCondition& fc) const override {
#ifdef VTOL_HAVE_PHYSICS
        return physics::computeMassProperties(ac, fc);
#else
        return simpleMassProperties(ac, fc);
#endif
    }

    JobId run(const Aircraft& ac, const RunCase& rc, JobEvents ev) override {
        reapFinished();
        auto job = std::make_shared<Job>();
        JobId id = ++nextId_;
        {
            std::lock_guard lk(jobsMu_);
            jobs_[id] = job;
        }
        job->th = std::thread([this, job, id, ac, rc, ev]() {
            geom::clearUpperVectorState();  // поток наследует «грязные» YMM вызывающего: штраф SSE<->AVX
            CaseResult r = execute(ac, rc, job->cancel, ev, id);
            if (ev.onFinished) {
                try { ev.onFinished(id, r); } catch (...) {}
            }
            job->done = true;
        });
        return id;
    }

    void cancel(JobId id) override {
        std::lock_guard lk(jobsMu_);
        if (auto it = jobs_.find(id); it != jobs_.end()) it->second->cancel = true;
    }

    CaseResult runBlocking(const Aircraft& ac, const RunCase& rc) override {
        geom::clearUpperVectorState();  // вызывающий поток (GUI) мог оставить «грязные» YMM
        std::atomic<bool> c{false};
        return execute(ac, rc, c, {}, 0);
    }

    void exportCsv(const CaseResult& r, const std::string& path) const override {
        if (fs::path(path).has_parent_path()) fs::create_directories(fs::path(path).parent_path());
        writeCsv(path, csvHeader(r), csvRows(r));
    }

    void exportVtk(const PointResult& r, const std::string& dir) const override {
        fs::create_directories(dir);
        fs::path d(dir);
        std::vector<std::pair<std::string, double>> ser;
        for (size_t i = 0; i < r.fields.size(); ++i) {
            std::string fn = safe(r.fields[i].name.empty() ? "field" + std::to_string(i) : r.fields[i].name) + ".vtu";
            geom::writeVtu(r.fields[i], (d / fn).string(), r.fields[i].points.size() > 20000);
            ser.push_back({fn, double(i)});
        }
        if (!ser.empty()) geom::writePvd(ser, (d / "fields.pvd").string());
        if (!r.lines.empty()) geom::writeVtp(r.lines, (d / "lines.vtp").string());
        for (const auto& s : r.spanLoads) {
            std::vector<std::string> h{"y_m", "chord_m", "cl", "cd", "cm", "Re", "circulation_m2s", "shear_N", "bending_Nm", "torsion_Nm"};
            std::vector<std::vector<std::string>> rows;
            for (size_t i = 0; i < s.y.size(); ++i) {
                auto at = [&](const std::vector<double>& v) { return i < v.size() ? fmt(v[i]) : std::string(); };
                rows.push_back({at(s.y), at(s.chord), at(s.cl), at(s.cd), at(s.cm), at(s.Re), at(s.circulation), at(s.shear),
                                at(s.bendingMoment), at(s.torsion)});
            }
            writeCsv((d / ("spanload_" + safe(s.surfaceId) + ".csv")).string(), h, rows);
        }
        for (const auto& x : r.rotors) {
            std::vector<std::string> h{"r_R", "dT_dr_Npm", "dQ_dr_N", "inflow_deg", "alpha_deg", "Re"};
            std::vector<std::vector<std::string>> rows;
            for (size_t i = 0; i < x.rR.size(); ++i) {
                auto at = [&](const std::vector<double>& v) { return i < v.size() ? fmt(v[i]) : std::string(); };
                rows.push_back({at(x.rR), at(x.dTdr), at(x.dQdr), at(x.inflowAngleDeg), at(x.alphaDeg), at(x.Re)});
            }
            writeCsv((d / ("rotor_" + safe(x.rotorId) + ".csv")).string(), h, rows);
        }
        for (const auto& p : r.polars) {
            std::vector<std::string> h{"alpha_deg", "cl", "cd", "cm", "xtr_top", "xtr_bot"};
            std::vector<std::vector<std::string>> rows;
            for (const auto& q : p.points) rows.push_back({fmt(q.alphaDeg), fmt(q.cl), fmt(q.cd), fmt(q.cm), fmt(q.xtrTop), fmt(q.xtrBot)});
            char re[32];
            std::snprintf(re, sizeof re, "_Re%.0f", p.Re);
            writeCsv((d / ("polar_" + safe(p.airfoil) + re + ".csv")).string(), h, rows);
            if (!p.cp.empty()) {
                std::vector<std::vector<std::string>> cr;
                for (size_t i = 0; i < p.cp.size(); ++i) cr.push_back({i < p.cpX.size() ? fmt(p.cpX[i]) : "", fmt(p.cp[i])});
                writeCsv((d / ("cp_" + safe(p.airfoil) + re + ".csv")).string(), {"x_c", "Cp"}, cr);
            }
        }
        toJson(r).saveFile((d / "point.json").string(), 1);
    }

    std::vector<DesignFinding> reviewDesign(const Aircraft& ac, const std::vector<CaseResult>& results) const override {
        DesignChecks chk;
        {
            std::lock_guard lk(docsMu_);
            chk = checks_;
        }
        return reviewFindings(ac, results, chk);
    }

    void exportAvl(const Aircraft& ac, const std::string& path) const override {
        AvlHeader h;
        writeAvl(ac, path, h);
        if (!ac.masses.empty()) writeAvlMass(ac.masses, fs::path(path).replace_extension(".mass").string());
    }

private:
    struct Job {
        std::atomic<bool> cancel{false};
        std::atomic<bool> done{false};
        std::thread th;
    };

    static std::string safe(const std::string& s) {
        std::string o;
        for (char c : s) o += (std::isalnum((unsigned char)c) || c == '-' || c == '_' || c == '.') ? c : '_';
        return o.empty() ? "x" : o;
    }

    void reapFinished() {
        std::vector<std::shared_ptr<Job>> done;
        {
            std::lock_guard lk(jobsMu_);
            for (auto it = jobs_.begin(); it != jobs_.end();) {
                if (it->second->done) { done.push_back(it->second); it = jobs_.erase(it); }
                else ++it;
            }
        }
        for (auto& j : done)
            if (j->th.joinable()) j->th.join();
    }

    CaseResult execute(const Aircraft& ac, const RunCase& rc, std::atomic<bool>& cancel, const JobEvents& ev, JobId id) {
        auto t0 = std::chrono::steady_clock::now();
        CaseResult res;
        res.caseId = rc.id;
        std::string solverId = rc.solverId;
        std::map<std::string, std::string> options = rc.options;
        if (rc.trim) {
            if (reg_->has("trim")) {
                options["inner"] = rc.solverId;
                solverId = "trim";
            } else {
                res.messages.push_back({Message::Level::Warning, "балансировка запрошена, но решатель \"trim\" не зарегистрирован — счёт без балансировки"});
            }
        }
        res.solverId = solverId;
        std::mutex evMu;
        // Прогресс отправляется только под evMu и никогда не убывает: точки завершаются в разных
        // потоках, и без этого поздний поток мог прислать 0.75 после 1.0 (гонка, найдена проверкой).
        double sentFrac = 0;
        auto emitProgressLocked = [&](double f, const std::string& stage) {
            if (!ev.onProgress) return;
            sentFrac = std::max(sentFrac, std::clamp(f, 0.0, 1.0));
            try { ev.onProgress(id, sentFrac, stage); } catch (...) {}
        };
        auto log = [&](Message m) {
            std::lock_guard lk(evMu);
            if (ev.onLog) { try { ev.onLog(id, m); } catch (...) {} }
        };
        auto finish = [&](Status s, const std::string& why) {
            res.status = s;
            if (!why.empty()) {
                res.messages.push_back({Message::Level::Error, why});
                log(res.messages.back());
            }
            res.wallTimeSec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            return res;
        };
        if (!reg_->has(solverId)) {
            std::string avail;
            for (const auto& s : reg_->list()) avail += (avail.empty() ? "" : ", ") + s.id;
            return finish(Status::Unsupported, "решатель \"" + solverId + "\" не зарегистрирован (есть: " + (avail.empty() ? "нет" : avail) + ")");
        }
        auto errors = validate(ac);
        // Отсутствующий файл сетки — не повод отказаться от расчёта решателями, которым сетка не нужна
        std::erase_if(errors, [](const std::string& s) { return s.find("файл сетки не найден") != std::string::npos; });
        if (!errors.empty()) {
            for (const auto& e : errors) res.messages.push_back({Message::Level::Error, e});
            return finish(Status::InvalidInput, "геометрия не прошла проверку (" + std::to_string(errors.size()) + " ошибок)");
        }
        std::vector<SweepPoint> conds;
        try {
            conds = expandSweeps(rc, ac);
        } catch (const std::exception& e) {
            return finish(Status::InvalidInput, e.what());
        }
        const size_t n = conds.size();
        res.points.resize(n);
        std::unique_ptr<ISolver> proto = reg_->create(solverId);
        if (!proto) return finish(Status::Error, "фабрика решателя \"" + solverId + "\" вернула пустой объект");
        unsigned hw = std::max(1u, std::thread::hardware_concurrency());
        unsigned nThreads = hw;
        if (auto it = options.find("threads"); it != options.end()) {
            try { nThreads = unsigned(std::max(1, std::stoi(it->second))); } catch (...) {}
        }
        if (!proto->threadSafe()) nThreads = 1;
        nThreads = unsigned(std::min<size_t>(nThreads, n));
        if (nThreads == 0) nThreads = 1;

        std::atomic<size_t> next{0}, done{0};
        std::vector<char> finished(n, 0);
        const bool keepSolverCondition = (solverId == "trim");
        auto worker = [&](ISolver* solver) {
            geom::clearUpperVectorState();
            std::unique_ptr<ISolver> own;
            if (!solver) {
                own = reg_->create(solverId);
                solver = own.get();
            }
            while (!cancel) {
                size_t i = next++;
                if (i >= n) break;
                ProgressSink sink;
                sink.cancelled = &cancel;
                sink.log = [&](const Message& m) { log(m); };
                sink.progress = [&, i](double f, const std::string& stage) {
                    std::lock_guard lk(evMu);
                    double tot = (double(done.load()) + std::clamp(f, 0.0, 1.0)) / double(n);
                    emitProgressLocked(tot, "точка " + std::to_string(i + 1) + "/" + std::to_string(n) + ": " + stage);
                };
                PointResult pr;
                try {
                    const Aircraft& acp = conds[i].aircraft ? *conds[i].aircraft : ac;
                    pr = solver->solvePoint(acp, conds[i].condition, options, sink);
                } catch (const std::exception& e) {
                    pr = PointResult{};
                    pr.status = Status::Error;
                    pr.messages.push_back({Message::Level::Error, std::string("исключение решателя: ") + e.what()});
                } catch (...) {
                    pr = PointResult{};
                    pr.status = Status::Error;
                    pr.messages.push_back({Message::Level::Error, "неизвестное исключение решателя"});
                }
                if (!keepSolverCondition) pr.condition = conds[i].condition;
                res.points[i] = std::move(pr);
                finished[i] = 1;
                std::lock_guard lk(evMu);
                size_t d = ++done;  // под тем же мьютексом, что и отправка: порядок d совпадает с порядком событий
                if (ev.onPoint) { try { ev.onPoint(id, res.points[i]); } catch (...) {} }
                emitProgressLocked(double(d) / double(n), "готово точек: " + std::to_string(d) + "/" + std::to_string(n));
            }
        };
        if (nThreads == 1) {
            worker(proto.get());
        } else {
            std::vector<std::thread> pool;
            for (unsigned t = 0; t < nThreads; ++t) pool.emplace_back(worker, t == 0 ? proto.get() : nullptr);
            for (auto& t : pool) t.join();
        }
        for (const auto& p : res.points)
            for (const auto& f : p.findings) {
                DesignFinding g = f;
                if (g.where.empty()) g.where = "case:" + rc.id;
                mergeFinding(res.findings, g);
            }
        sortFindings(res.findings);
        size_t bad = 0, ok = 0;
        for (size_t i = 0; i < n; ++i) {
            if (!finished[i]) {
                res.points[i].condition = conds[i].condition;
                res.points[i].status = Status::Cancelled;
            }
            if (res.points[i].status == Status::Ok) ++ok; else ++bad;
        }
        if (cancel) return finish(Status::Cancelled, "");
        if (ok == 0 && n > 0) {
            Status s = res.points.front().status;
            return finish(s, "ни одна точка не посчитана");
        }
        if (bad > 0) res.messages.push_back({Message::Level::Warning, std::to_string(bad) + " из " + std::to_string(n) + " точек со статусом не ok"});
        return finish(Status::Ok, "");
    }

    std::shared_ptr<Registry> reg_;
    mutable std::mutex docsMu_;
    std::map<std::string, Json> docs_;
    DesignChecks checks_;
    std::mutex jobsMu_;
    std::map<JobId, std::shared_ptr<Job>> jobs_;
    std::atomic<int> nextId_{0};
};

}  // namespace

std::unique_ptr<IEngine> createEngine(std::shared_ptr<Registry> registry) {
    return std::make_unique<Engine>(std::move(registry));
}

}  // namespace vtol::core

namespace vtol::core {
std::unique_ptr<IEngine> createEngine() {
    auto reg = std::make_shared<Registry>();
#ifdef VTOL_HAVE_PHYSICS
    physics::registerSolvers(*reg);
#endif
    return createEngine(reg);
}
}  // namespace vtol::core
