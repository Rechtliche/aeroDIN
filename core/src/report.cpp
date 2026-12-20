// Отчёт по расчёту: модель документа, HTML/SVG, эталоны. Описание — vtol/core/report.hpp.
#include "vtol/core/report.hpp"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <tuple>
#include <stdexcept>

#include "vtol/core/json.hpp"

namespace fs = std::filesystem;

namespace vtol::core {

namespace {

constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();

// Число без зависимости от локали (QApplication на Linux ставит setlocale(LC_ALL, "")).
std::string numDot(double v, int sig = 6) {
    if (!std::isfinite(v)) return "NaN";
    char buf[64];
    auto r = std::to_chars(buf, buf + sizeof buf, v, std::chars_format::general, sig);
    return std::string(buf, r.ptr);
}

// Число для людей: 5 значащих цифр, десятичная запятая, «—» для NaN; остаток округления (|v| < 1e-10) = 0.
std::string num(double v, int sig = 5) {
    if (!std::isfinite(v)) return "—";
    if (std::abs(v) < 1e-10) v = 0;
    std::string s = numDot(v, sig);
    for (char& c : s)
        if (c == '.') c = ',';
    if (s.rfind("-", 0) == 0) s = "−" + s.substr(1);
    return s;
}

std::string pct(double frac, int sig = 3) { return std::isfinite(frac) ? num(frac * 100, sig) + " %" : "—"; }

std::string esc(const std::string& s) {
    std::string o;
    o.reserve(s.size());
    for (char c : s) {
        switch (c) {
            case '&': o += "&amp;"; break;
            case '<': o += "&lt;"; break;
            case '>': o += "&gt;"; break;
            case '"': o += "&quot;"; break;
            default: o += c;
        }
    }
    return o;
}

std::string statusRu(Status s) {
    switch (s) {
        case Status::Ok: return "ок";
        case Status::NotConverged: return "не сошлось";
        case Status::InvalidInput: return "ошибка ввода";
        case Status::Unsupported: return "не поддерживается";
        case Status::Cancelled: return "отменено";
        case Status::Error: return "ошибка";
    }
    return "?";
}

std::string severityRu(DesignFinding::Severity s) {
    switch (s) {
        case DesignFinding::Severity::Info: return "инфо";
        case DesignFinding::Severity::Warning: return "предупреждение";
        case DesignFinding::Severity::Critical: return "критично";
    }
    return "?";
}

std::string roleRu(SurfaceRole r) {
    switch (r) {
        case SurfaceRole::Wing: return "крыло";
        case SurfaceRole::HorizontalTail: return "стабилизатор";
        case SurfaceRole::VerticalTail: return "киль";
        case SurfaceRole::VTail: return "V-оперение";
        case SurfaceRole::Canard: return "канард";
        case SurfaceRole::Fin: return "киль (плавник)";
        case SurfaceRole::Winglet: return "винглет";
        default: return "прочее";
    }
}

std::string sweepParamRu(const Sweep& s) {
    switch (s.param) {
        case Sweep::Param::Alpha: return "α, °";
        case Sweep::Param::Beta: return "β, °";
        case Sweep::Param::Airspeed: return "V, м/с";
        case Sweep::Param::Tilt: return "наклон " + (s.target.empty() ? std::string("роторов") : s.target) + ", °";
        case Sweep::Param::Rpm: return "обороты " + (s.target.empty() ? std::string("роторов") : s.target) + ", об/мин";
        case Sweep::Param::Control: return s.target + ", °";
        case Sweep::Param::HeightAboveGround: return "высота над землёй, м";
        case Sweep::Param::Altitude: return "высота полёта, м";
        case Sweep::Param::Geometry: return s.target;
    }
    return "?";
}

const SolverInfo* findSolver(const std::vector<SolverInfo>& v, const std::string& id) {
    for (const auto& s : v)
        if (s.id == id) return &s;
    return nullptr;
}

const RunCase* findCase(const std::vector<RunCase>& v, const std::string& id) {
    for (const auto& c : v)
        if (c.id == id) return &c;
    return nullptr;
}

// Значение параметра серии в точке (по условию; для Geometry — по индексу).
double sweepValue(const Sweep& s, const PointResult& p, size_t index) {
    const auto& c = p.condition;
    auto rotorVal = [&](bool tilt) {
        if (!s.target.empty()) {
            auto it = c.rotors.find(s.target);
            return it == c.rotors.end() ? kNaN : (tilt ? it->second.tiltDeg : it->second.rpm);
        }
        for (const auto& [id, st] : c.rotors) return tilt ? st.tiltDeg : st.rpm;
        return kNaN;
    };
    switch (s.param) {
        case Sweep::Param::Alpha: return c.alphaDeg;
        case Sweep::Param::Beta: return c.betaDeg;
        case Sweep::Param::Airspeed: return c.airspeed;
        case Sweep::Param::Tilt: return rotorVal(true);
        case Sweep::Param::Rpm: return rotorVal(false);
        case Sweep::Param::Control: {
            auto it = c.controlsDeg.find(s.target);
            return it == c.controlsDeg.end() ? kNaN : it->second;
        }
        case Sweep::Param::HeightAboveGround: return c.heightAboveGround;
        case Sweep::Param::Altitude: return c.altitude;
        case Sweep::Param::Geometry: return s.from + s.step * double(index);
    }
    return kNaN;
}

bool coeffShown(const PointResult& p, Coefficients::Bit b, double v) {
    return p.coeffs.filled ? p.coeffs.has(b) : v != 0;
}

bool isUncertaintyKey(const std::string& k) {
    return k.rfind("d(", 0) == 0 || k.rfind("share(", 0) == 0 || k.rfind("relerr(", 0) == 0;
}

// Длина размаха половины поверхности в плоскости y–z и площадь (трапеции между сечениями).
void surfaceSize(const LiftingSurface& s, double& span, double& area) {
    span = area = 0;
    for (size_t i = 0; i + 1 < s.sections.size(); ++i) {
        const auto &a = s.sections[i], &b = s.sections[i + 1];
        const double len = std::hypot(b.leadingEdge.y - a.leadingEdge.y, b.leadingEdge.z - a.leadingEdge.z);
        span += len;
        area += 0.5 * (a.chord + b.chord) * len;
    }
    if (s.mirrorY) { span *= 2; area *= 2; }
}

ReportBlock heading(const std::string& t, int level) {
    ReportBlock b;
    b.kind = ReportBlock::Kind::Heading;
    b.level = level;
    b.text = t;
    return b;
}
ReportBlock para(const std::string& t) {
    ReportBlock b;
    b.kind = ReportBlock::Kind::Paragraph;
    b.text = t;
    return b;
}
ReportBlock note(const std::string& t, int sev) {
    ReportBlock b;
    b.kind = ReportBlock::Kind::Note;
    b.text = t;
    b.severity = sev;
    return b;
}
ReportBlock tableBlock(ReportTable t) {
    ReportBlock b;
    b.kind = ReportBlock::Kind::Table;
    if (t.rowClass.size() < t.rows.size()) t.rowClass.resize(t.rows.size(), 0);
    b.table = std::move(t);
    return b;
}
ReportBlock chartBlock(ReportChart c) {
    ReportBlock b;
    b.kind = ReportBlock::Kind::Chart;
    b.chart = std::move(c);
    return b;
}

bool chartHasData(const ReportChart& c) {
    for (const auto& s : c.series)
        for (size_t i = 0; i < s.x.size() && i < s.y.size(); ++i)
            if (std::isfinite(s.x[i]) && std::isfinite(s.y[i])) return true;
    return false;
}

const char* const kSeriesColors[] = {"#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"};
constexpr int kMaxSeries = 8;

}  // namespace

// ---------------- величины ----------------

std::optional<double> quantityValue(const PointResult& p, const std::string& nameIn) {
    std::string name = nameIn;
    const auto& k = p.coeffs;
    using B = Coefficients::Bit;
    struct C { const char* n; B b; double v; };
    for (const C& c : {C{"CL", B::kCL, k.CL}, C{"CD", B::kCD, k.CD}, C{"CY", B::kCY, k.CY}, C{"Cl", B::kCl, k.Cl},
                       C{"Cm", B::kCm, k.Cm}, C{"Cn", B::kCn, k.Cn}, C{"CDi", B::kCDi, k.CDi}, C{"CDp", B::kCDp, k.CDp}})
        if (name == c.n) {
            if (k.filled && !k.has(c.b)) return std::nullopt;
            return c.v;
        }
    const auto& c = p.condition;
    if (name == "V_ms" || name == "V") return c.airspeed;
    if (name == "alpha_deg" || name == "alpha") return c.alphaDeg;
    if (name == "beta_deg" || name == "beta") return c.betaDeg;
    if (name == "altitude_m") return c.altitude;
    const auto& w = p.total;
    if (name == "Fx_N") return w.force.x;
    if (name == "Fy_N") return w.force.y;
    if (name == "Fz_N") return w.force.z;
    if (name == "Mx_Nm") return w.moment.x;
    if (name == "My_Nm") return w.moment.y;
    if (name == "Mz_Nm") return w.moment.z;
    if (p.derivatives) {
        const auto& d = *p.derivatives;
        static const std::map<std::string, double StabilityDerivatives::*> dm{
            {"CLa_rad", &StabilityDerivatives::CLa}, {"CLa", &StabilityDerivatives::CLa},
            {"CYb_rad", &StabilityDerivatives::CYb}, {"CYb", &StabilityDerivatives::CYb},
            {"Clb_rad", &StabilityDerivatives::Clb}, {"Clb", &StabilityDerivatives::Clb},
            {"Cma_rad", &StabilityDerivatives::Cma}, {"Cma", &StabilityDerivatives::Cma},
            {"Cnb_rad", &StabilityDerivatives::Cnb}, {"Cnb", &StabilityDerivatives::Cnb},
            {"CLq", &StabilityDerivatives::CLq}, {"Cmq", &StabilityDerivatives::Cmq}, {"Clp", &StabilityDerivatives::Clp},
            {"Cnr", &StabilityDerivatives::Cnr}, {"Clr", &StabilityDerivatives::Clr}, {"Cnp", &StabilityDerivatives::Cnp},
            {"Xnp_m", &StabilityDerivatives::neutralPointX}, {"Xnp", &StabilityDerivatives::neutralPointX},
            {"SM_mac", &StabilityDerivatives::staticMarginMac}, {"SM", &StabilityDerivatives::staticMarginMac}};
        if (auto it = dm.find(name); it != dm.end()) return d.*(it->second);
    }
    for (const auto& r : p.rotors) {
        const std::string pre = r.rotorId + "_";
        if (name.rfind(pre, 0) != 0) continue;
        const std::string f = name.substr(pre.size());
        if (f == "rpm") return r.rpm;
        if (f == "T_N") return r.thrust;
        if (f == "Q_Nm") return r.torque;
        if (f == "P_W") return r.power;
        if (f == "eta") return r.efficiency;
        if (f == "FM") return r.figureOfMerit;
        if (f == "CT") return r.CT;
        if (f == "CP") return r.CP;
        if (f == "J") return r.advanceRatio;
        if (f == "tipMach") return r.tipMach;
        if (f == "Vslip_ms") return r.slipstreamVelocity;
    }
    if (auto it = p.scalars.find(name); it != p.scalars.end()) return it->second;
    return std::nullopt;
}

std::vector<ConditionCheckRow> checkConditions(const ReferenceConditions& rc, const Aircraft& ac, const FlightCondition& fc) {
    std::vector<ConditionCheckRow> out;
    auto rel = [&](const char* name, std::optional<double> r, double o) {
        ConditionCheckRow row;
        row.name = name;
        row.ref = r;
        row.ours = o;
        row.tolerance = "±0,5 %";
        row.ok = r && std::abs(o - *r) <= 0.005 * std::max(std::abs(*r), 1e-12);
        out.push_back(row);
    };
    auto absd = [&](const std::string& name, std::optional<double> r, std::optional<double> o, double tol, const char* tolText) {
        ConditionCheckRow row;
        row.name = name;
        row.ref = r;
        row.ours = o;
        row.tolerance = tolText;
        row.ok = r && o && std::abs(*o - *r) <= tol * (1 + 1e-9);
        out.push_back(row);
    };
    rel("Sref, м²", rc.Sref, ac.refArea);
    rel("Cref, м", rc.Cref, ac.refChord);
    rel("Bref, м", rc.Bref, ac.refSpan);
    absd("Xref, м", rc.Xref, ac.refPoint.x, 0.001, "±1 мм");
    absd("Yref, м", rc.Yref, ac.refPoint.y, 0.001, "±1 мм");
    absd("Zref, м", rc.Zref, ac.refPoint.z, 0.001, "±1 мм");
    absd("α, °", rc.alphaDeg, fc.alphaDeg, 0.1, "±0,1°");
    absd("β, °", rc.betaDeg, fc.betaDeg, 0.1, "±0,1°");
    {
        ConditionCheckRow row;
        row.name = "Mach";
        row.ref = rc.mach;
        row.ours = fc.atm.a > 0 ? fc.airspeed / fc.atm.a : 0.0;
        row.tolerance = "1/√(1−M²) ±0,5 %";
        auto pg = [](double m) { return m < 0.99 ? 1 / std::sqrt(1 - m * m) : kNaN; };
        row.ok = rc.mach && std::abs(pg(*row.ours) - pg(*rc.mach)) <= 0.005 * pg(*rc.mach);
        out.push_back(row);
    }
    // рули: каждый руль эталона против нашего (по соответствию имён или по тому же имени; нет у нас — 0°),
    // и каждый наш отклонённый руль, которого нет в эталоне (у эталона он 0°)
    std::set<std::string> covered;
    for (const auto& [name, deg] : rc.controlsDeg) {
        auto m = rc.controlMap.find(name);
        const std::string ours = m != rc.controlMap.end() ? m->second : name;
        covered.insert(ours);
        auto it = fc.controlsDeg.find(ours);
        const double od = it != fc.controlsDeg.end() ? it->second : 0.0;
        absd("руль " + name + (ours != name ? " → " + ours : "") + (it == fc.controlsDeg.end() ? " (у нас нет, 0)" : "") + ", °", deg, od,
             0.1, "±0,1°");
    }
    for (const auto& [name, deg] : fc.controlsDeg)
        if (!covered.count(name) && std::abs(deg) > 1e-12) absd("руль " + name + " (в эталоне нет, 0), °", 0.0, deg, 0.1, "±0,1°");
    return out;
}

ReportComparison compare(const ReportReference& ref, const std::vector<CaseResult>& results, const Aircraft* ac) {
    ReportComparison c;
    c.ref = ref;
    c.relDev = kNaN;
    for (const auto& r : results) {
        if (!ref.caseId.empty() && r.caseId != ref.caseId) continue;
        if (ref.point < 0 || size_t(ref.point) >= r.points.size()) continue;
        auto v = quantityValue(r.points[size_t(ref.point)], ref.quantity);
        if (!v || !std::isfinite(*v)) continue;
        c.found = true;
        if (c.ref.caseId.empty()) c.ref.caseId = r.caseId;
        c.ours = *v;
        c.absDev = c.ours - ref.value;
        c.relDev = ref.value != 0 ? c.absDev / std::abs(ref.value) : kNaN;
        if (ref.tolerance < 0) {
            c.verdict = ReportComparison::Verdict::NoTolerance;
        } else {
            const double lim = ref.relative ? ref.tolerance * std::abs(ref.value) : ref.tolerance;
            c.verdict = std::abs(c.absDev) <= lim * (1 + 1e-12) ? ReportComparison::Verdict::Pass : ReportComparison::Verdict::Fail;
        }
        if (ac && ref.conditions) {
            for (const auto& row : checkConditions(*ref.conditions, *ac, r.points[size_t(ref.point)].condition))
                if (!row.ok) {
                    c.verdict = ReportComparison::Verdict::ConditionsMismatch;
                    break;
                }
        }
        return c;
    }
    c.verdict = ReportComparison::Verdict::Missing;
    return c;
}

// ---------------- эталоны ----------------

std::vector<ReportReference> referencesFromAvlSt(const std::string& stFile, const std::string& caseId, int point,
                                                const std::map<std::string, std::string>& controlMap) {
    std::ifstream f(stFile, std::ios::binary);
    if (!f) throw std::runtime_error("эталоны: нет файла AVL " + stFile);
    std::stringstream ss;
    ss << f.rdbuf();
    const std::string text = ss.str();
    if (text.find("Stability-axis derivatives") == std::string::npos)
        throw std::runtime_error("эталоны: " + stFile + " — не вывод ST программы AVL (нет «Stability-axis derivatives»)");
    // «name = value»: первое вхождение после метки производных (CLtot и т. п. выше — не нужны)
    const size_t from = text.find("Stability-axis derivatives");
    auto grab = [&](const std::string& key) -> std::optional<double> {
        size_t pos = from;
        while ((pos = text.find(key, pos)) != std::string::npos) {
            const bool leftOk = pos == 0 || std::isspace(static_cast<unsigned char>(text[pos - 1]));
            size_t q = pos + key.size();
            while (q < text.size() && text[q] == ' ') ++q;
            if (leftOk && q < text.size() && text[q] == '=') {
                ++q;
                while (q < text.size() && text[q] == ' ') ++q;
                double v = 0;
                auto r = std::from_chars(text.data() + q, text.data() + text.size(), v);
                if (r.ec == std::errc()) return v;
            }
            pos += key.size();
        }
        return std::nullopt;
    };
    const std::string src = "AVL " + fs::path(stFile).filename().string();
    // шапка (до «Stability-axis derivatives»): опорные величины, режим, рули
    auto cond = std::make_shared<ReferenceConditions>();
    cond->source = src;
    cond->controlMap = controlMap;
    {
        const std::string head = text.substr(0, from);
        auto hgrab = [&](const std::string& key) -> std::optional<double> {
            for (size_t pos = 0; (pos = head.find(key, pos)) != std::string::npos; pos += key.size()) {
                const bool leftOk = pos == 0 || std::isspace(static_cast<unsigned char>(head[pos - 1]));
                size_t q = pos + key.size();
                while (q < head.size() && head[q] == ' ') ++q;
                if (!leftOk || q >= head.size() || head[q] != '=') continue;
                ++q;
                while (q < head.size() && head[q] == ' ') ++q;
                double v = 0;
                const char* b = head.data() + q;
                if (*b == '+') ++b;
                auto r = std::from_chars(b, head.data() + head.size(), v);
                if (r.ec == std::errc()) return v;
            }
            return std::nullopt;
        };
        cond->Sref = hgrab("Sref");
        cond->Cref = hgrab("Cref");
        cond->Bref = hgrab("Bref");
        cond->Xref = hgrab("Xref");
        cond->Yref = hgrab("Yref");
        cond->Zref = hgrab("Zref");
        cond->alphaDeg = hgrab("Alpha");
        cond->betaDeg = hgrab("Beta");
        cond->mach = hgrab("Mach");
        if (size_t c = head.find("Configuration:"); c != std::string::npos) {
            size_t e = head.find('\n', c);
            std::string conf = head.substr(c + 14, e == std::string::npos ? std::string::npos : e - c - 14);
            while (!conf.empty() && std::isspace(static_cast<unsigned char>(conf.back()))) conf.pop_back();
            while (!conf.empty() && std::isspace(static_cast<unsigned char>(conf.front()))) conf.erase(conf.begin());
            cond->configuration = conf;
        }
        // рули: строки «имя = значение» с одним «=» после блока Trefftz (CLff/CYff) и до черты
        size_t c = head.find("Trefftz");
        if (c != std::string::npos) c = head.find('\n', head.find('\n', c) + 1);
        std::istringstream ls(c == std::string::npos ? std::string() : head.substr(c + 1));
        for (std::string line; std::getline(ls, line);) {
            if (line.find("---") != std::string::npos) break;
            const size_t eq = line.find('=');
            if (eq == std::string::npos || line.find('=', eq + 1) != std::string::npos) continue;
            std::string name = line.substr(0, eq);
            while (!name.empty() && std::isspace(static_cast<unsigned char>(name.back()))) name.pop_back();
            while (!name.empty() && std::isspace(static_cast<unsigned char>(name.front()))) name.erase(name.begin());
            size_t q = eq + 1;
            while (q < line.size() && line[q] == ' ') ++q;
            double v = 0;
            if (!name.empty() && name.find(' ') == std::string::npos &&
                std::from_chars(line.data() + q, line.data() + line.size(), v).ec == std::errc())
                cond->controlsDeg[name] = v;
        }
    }
    // допуски CONTRIBUTING.md: «VLM полной модели (совпадение с AVL, не истина)»
    struct K { const char* avl; const char* ours; double tol; bool rel; };
    const K keys[] = {{"CLa", "CLa_rad", 0.03, true}, {"Cma", "Cma_rad", 0.03, true}, {"Cnb", "Cnb_rad", 0.03, true},
                      {"Clb", "Clb_rad", 0.03, true}, {"CYb", "CYb_rad", -1, true},  {"CLq", "CLq", -1, true},
                      {"Cmq", "Cmq", -1, true},       {"Clp", "Clp", -1, true},      {"Cnr", "Cnr", -1, true},
                      {"Clr", "Clr", -1, true},       {"Cnp", "Cnp", -1, true},      {"Xnp", "Xnp_m", 0.003, false}};
    std::vector<ReportReference> out;
    for (const K& k : keys) {
        auto v = grab(k.avl);
        if (!v) continue;
        ReportReference r;
        r.caseId = caseId;
        r.point = point;
        r.quantity = k.ours;
        r.value = *v;
        r.tolerance = k.tol;
        r.relative = k.rel;
        r.source = src;
        r.conditions = cond;
        out.push_back(r);
    }
    if (out.empty()) throw std::runtime_error("эталоны: в " + stFile + " не найдено ни одной производной");
    return out;
}

std::vector<ReportReference> readReferences(const std::string& path) {
    Json j;
    try {
        j = Json::loadFile(path);
    } catch (const std::exception& e) {
        throw std::runtime_error("эталоны: " + path + ": " + e.what());
    }
    const fs::path base = fs::path(path).parent_path();
    std::vector<ReportReference> out;
    if (const Json* a = j.find("references")) {
        if (!a->isArray()) throw std::runtime_error("эталоны: «references» должен быть массивом");
        int n = 0;
        for (const Json& e : a->asArray()) {
            ++n;
            if (!e.contains("quantity") || !e.contains("value"))
                throw std::runtime_error("эталоны: в записи " + std::to_string(n) + " нужны «quantity» и «value»");
            ReportReference r;
            r.caseId = e.value("case", "");
            r.point = e.value("point", 1) - 1;  // в файле точки с 1, как в окне и в отчёте
            r.quantity = e.at("quantity").asString();
            r.value = e.at("value").asNumber();
            r.tolerance = e.value("tolerance", -1.0);
            r.relative = e.value("relative", true);
            r.source = e.value("source", "");
            out.push_back(r);
        }
    }
    if (const Json* a = j.find("avl")) {
        if (!a->isArray()) throw std::runtime_error("эталоны: «avl» должен быть массивом");
        for (const Json& e : a->asArray()) {
            fs::path f = e.at("file").asString();
            if (f.is_relative()) f = base / f;
            std::map<std::string, std::string> cmap;
            if (const Json* cm = e.find("controls")) {
                if (!cm->isObject()) throw std::runtime_error("эталоны: «controls» должен быть объектом {\"руль AVL\": \"наш руль\"}");
                for (const auto& [k, v] : cm->asObject()) cmap[k] = v.asString();
            }
            auto v = referencesFromAvlSt(f.string(), e.value("case", ""), e.value("point", 1) - 1, cmap);
            out.insert(out.end(), v.begin(), v.end());
        }
    }
    return out;
}

// ---------------- пределы методов ----------------

std::vector<std::string> methodLimits(const std::string& id) {
    // Источник: physics/README.md, раздел «Ограничения», и docs/CONTRACT.md. Меняется вместе с ними.
    static const std::map<std::string, std::vector<std::string>> m{
        {"panel2d",
         {"Cl max симметричных профилей 0,78–0,84 от XFOIL; при Re 2·10⁵ (ламинарные пузыри) — 0,88 от XFOIL.",
          "Cd от 10° до срыва занижен на 20–50 %. Лечится внешними полярами (Airfoil.polars).",
          "Пик Cp у носка при 160 панелях отличается примерно на 10 %; для точного Cp ставить panels ≥ 400.",
          "Только бесконечное крыло (2D); за cl max результат ненадёжен."}},
        {"vlm",
         {"Невязкий метод тонкой поверхности: толщина профиля не учитывается, срыв — только через вязкую поправку полос по полярам.",
          "Подъёмная сила тел — по теории тонкого тела: это верхняя граница, реальный эффект 40–100 % от неё.",
          "Полосы в струе винта за срывом: точность ±0,2 по Cl, решение неединственно (число несошедшихся полос — в сообщениях)."}},
        {"llt",
         {"Одна вихревая линия на половину (Вайсингер): сложная форма в плане, тела и обдув не описываются.",
          "Срыв — по полярам сечений; за cl max распределение ненадёжно."}},
        {"bemt",
         {"Калибровка сгенерированной лопасти (+0,8°, Cd ×2) подобрана по одному винту MV 22.1×7.4; для других винтов погрешность CT/CP не установлена.",
          "Явно заданная лопасть без калибровки (сверка NACA TR-640): CT завышен ×1,23…1,40 при CT ≥ 0,02, до ×1,62 у нулевой тяги.",
          "Винт с известной геометрией UIUC APC 10×4.7 без калибровки: тяга занижена на 17–23 % (NACA 4412) — профиль APC не опубликован.",
          "Винт в поступательном полёте лётными логами не проверен."}},
        {"coupled",
         {"BEMT + VLM: все ограничения vlm и bemt.",
          "Загрузка поверхностей в струе за срывом: точность ±0,2 по Cl, решение неединственно.",
          "Остановленный винт даёт только сопротивление (Cd 1,0 по NACA TR-464) — допущение без эталона."}},
        {"trim",
         {"Балансировка вызывает vlm/coupled/bemt: их ограничения переходят на результат.",
          "Лишние роторы распределяются по минимуму мощности (allocation MinPower); при rotorSet all решение может быть не единственным.",
          "Для крейсера tilt-tri нужна full6: продольная балансировка не парирует реактивный момент заднего винта."}},
        {"performance",
         {"Лётные характеристики по балансировкам самолётного режима: ограничения trim, bemt и vlm.",
          "КПД винта в крейсере лётными логами не проверен."}},
        {"loads",
         {"Нагрузки по силам VLM на присоединённых вихрях + вязкие добавки полос; полоса считается равномерно нагруженной.",
          "Разгрузка массами — для твёрдого тела без углового ускорения; аэроупругость не учитывается."}},
        {"noise",
         {"Тональный шум — Фокс Уильямс–Хокингс (формулировка 1 Фарассата, компактные элементы по BEMT); широкополосный — по Пеггу.",
          "При CL > 0,48 используется продолжение 10·lg(CL/0,4), выбранное по одному замеру (гексакоптер 15,1 кг): это не формула Пегга.",
          "Шум планера, отражение от земли и затухание в атмосфере не учитываются."}},
        {"uncertainty",
         {"Линейный перенос (method linear) верен для малых разбросов; при нелинейности сравнить с Монте-Карло (mc).",
          "err:cp — нижняя оценка по одному стенду (Hobbywing V6215); систематика явной лопасти (TR-640) в разброс не входит."}},
        {"sim6dof",
         {"Аэродинамика квазистационарная: нет членов α̇ и запаздывания следа.",
          "Гироскопика винтов — только при заданном Rotor.inertiaKgM2; динамика мотора не моделируется (обороты — вход).",
          "Реакция перемещения масс при наклоне роторов (dI/dt·ω) не учитывается; атмосфера постоянная.",
          "Углы поворотных гондол в VLM округляются до jointQuantDeg (по умолчанию 1°)."}},
    };
    auto it = m.find(id);
    return it == m.end() ? std::vector<std::string>{} : it->second;
}

// ---------------- графики и таблицы точки (общие для отчёта и окна) ----------------

bool reportChartHasData(const ReportChart& c) { return chartHasData(c); }

ReportChart spanLoadChart(const PointResult& p, SpanQuantity q) {
    ReportChart c;
    switch (q) {
        case SpanQuantity::Cl: c.caption = "Местный cl по размаху"; c.yLabel = "cl"; break;
        case SpanQuantity::CCl: c.caption = "Нагрузка c·cl по размаху"; c.yLabel = "c·cl, м"; break;
        case SpanQuantity::Shear: c.caption = "Перерезывающая сила Q"; c.yLabel = "Q, Н"; break;
        case SpanQuantity::Bending: c.caption = "Изгибающий момент"; c.yLabel = "Mизг, Н·м"; break;
        case SpanQuantity::Torsion: c.caption = "Крутящий момент"; c.yLabel = "Mкр, Н·м"; break;
    }
    c.xLabel = "s, м (слева < 0)";
    std::map<std::string, size_t> bySurf;
    for (const auto& sl : p.spanLoads) {
        std::string id = sl.surfaceId;
        if (id.size() > 5 && id.compare(id.size() - 5, 5, ":left") == 0) id.resize(id.size() - 5);
        if (!bySurf.count(id)) {
            if (int(c.series.size()) >= kMaxSeries) continue;
            bySurf[id] = c.series.size();
            ReportSeries s;
            s.name = id;
            c.series.push_back(s);
        }
        auto& s = c.series[bySurf[id]];
        for (size_t i = 0; i < sl.y.size(); ++i) {
            auto at = [&](const std::vector<double>& v) { return i < v.size() ? v[i] : kNaN; };
            double v = kNaN;
            switch (q) {
                case SpanQuantity::Cl: v = at(sl.cl); break;
                case SpanQuantity::CCl: v = at(sl.chord) * at(sl.cl); break;
                case SpanQuantity::Shear: v = at(sl.shear); break;
                case SpanQuantity::Bending: v = at(sl.bendingMoment); break;
                case SpanQuantity::Torsion: v = at(sl.torsion); break;
            }
            s.x.push_back(sl.y[i]);
            s.y.push_back(v);
        }
    }
    for (auto& s : c.series) {  // по возрастанию координаты
        std::vector<size_t> o(s.x.size());
        for (size_t i = 0; i < o.size(); ++i) o[i] = i;
        std::stable_sort(o.begin(), o.end(), [&](size_t a, size_t b) { return s.x[a] < s.x[b]; });
        std::vector<double> x, y;
        for (size_t i : o) { x.push_back(s.x[i]); y.push_back(s.y[i]); }
        s.x = x;
        s.y = y;
    }
    return c;
}

ReportChart vnChart(const PointResult& p) {
    ReportChart vn;
    vn.caption = "Диаграмма V–n (манёвр и порывы)";
    vn.xLabel = "V (EAS), м/с";
    vn.yLabel = "n";
    for (const auto& l : p.lines) {
        if (l.name.rfind("vn_", 0) != 0 || int(vn.series.size()) >= kMaxSeries) continue;
        ReportSeries s;
        s.name = l.name == "vn_maneuver" ? "манёвр" : l.name == "vn_gust_pos" ? "порыв +" : l.name == "vn_gust_neg" ? "порыв −" : l.name;
        for (const auto& q : l.points) { s.x.push_back(q.x); s.y.push_back(q.y); }
        vn.series.push_back(s);
    }
    return vn;
}

ReportChart noiseSpectrumChart(const PointResult& p) {
    ReportChart sp;
    sp.caption = "Спектр шума";
    sp.xLabel = "частота, Гц";
    sp.yLabel = "SPL, дБ (20 мкПа)";
    sp.logX = true;
    for (const auto& l : p.lines) {
        if (l.name.rfind("noise_spectrum", 0) != 0) continue;
        ReportSeries s;
        const bool tones = l.name == "noise_spectrum";
        s.name = tones ? "тоны BPF" : "широкополосный (1/3 октавы)";
        s.markers = tones;
        for (size_t i = 0; i < l.points.size(); ++i) {
            const double L = i < l.scalar.size() ? l.scalar[i] : l.points[i].z;
            if (tones && L < 0) continue;  // ниже порога слышимости (у оси винта — математический ноль)
            s.x.push_back(l.points[i].x);
            s.y.push_back(L);
        }
        sp.series.push_back(s);
    }
    return sp;
}

ReportChart noiseDirectivityChart(const PointResult& p) {
    ReportChart dir;
    dir.caption = "Направленность шума (0° — вниз, 90° — вперёд, 180° — вверх)";
    dir.xLabel = "угол φ, °";
    dir.yLabel = "OASPL, дБ";
    ReportSeries ds;
    ds.name = "OASPL";
    const std::string pre = "noise_OASPL_dB_phi";
    std::vector<std::pair<double, double>> v;
    for (const auto& [n, x] : p.scalars)
        if (n.rfind(pre, 0) == 0) v.push_back({std::atof(n.c_str() + pre.size()), x});
    std::sort(v.begin(), v.end());
    for (const auto& [a, b] : v) { ds.x.push_back(a); ds.y.push_back(b); }
    if (!ds.x.empty()) dir.series.push_back(ds);
    return dir;
}

std::vector<std::string> timeSeriesNames(const PointResult& p) {
    std::vector<std::string> v;
    for (const auto& l : p.lines)
        if (l.name.rfind("ts:", 0) == 0 && std::find(v.begin(), v.end(), l.name.substr(3)) == v.end()) v.push_back(l.name.substr(3));
    return v;
}

ReportChart timeSeriesChart(const PointResult& p, const std::vector<std::string>& names) {
    ReportChart c;
    c.xLabel = "t, с";
    for (const auto& n : names) {
        for (const auto& l : p.lines) {
            if (l.name != "ts:" + n || int(c.series.size()) >= kMaxSeries) continue;
            ReportSeries s;
            s.name = n;
            for (const auto& q : l.points) { s.x.push_back(q.x); s.y.push_back(q.y); }
            c.series.push_back(s);
            break;
        }
    }
    std::string list;
    for (const auto& s : c.series) list += (list.empty() ? "" : ", ") + s.name;
    c.caption = list + " по времени";
    c.yLabel = c.series.size() == 1 ? c.series[0].name : "значение";
    return c;
}

ReportChart trajectoryChart(const PointResult& p) {
    ReportChart c;
    c.caption = "Траектория: высота от пути на север";
    c.xLabel = "север, м";
    c.yLabel = "высота, м";
    for (const auto& l : p.lines) {
        if (l.name != "sim_trajectory") continue;
        ReportSeries s;
        s.name = "траектория";
        for (const auto& q : l.points) { s.x.push_back(-q.x); s.y.push_back(q.z); }  // оси геометрии: x = −север, z = высота
        c.series.push_back(s);
        break;
    }
    return c;
}

std::vector<UncertaintyRow> uncertaintyRows(const PointResult& p) {
    std::vector<UncertaintyRow> rows;
    auto get = [&](const std::string& k) {
        auto it = p.scalars.find(k);
        return it == p.scalars.end() ? kNaN : it->second;
    };
    const std::string suf = "_nominal";
    for (const auto& [k, v] : p.scalars) {
        if (k.size() <= suf.size() || k.compare(k.size() - suf.size(), suf.size(), suf) != 0 || isUncertaintyKey(k)) continue;
        UncertaintyRow r;
        r.quantity = k.substr(0, k.size() - suf.size());
        r.nominal = v;
        r.mean = get(r.quantity + "_mean");
        r.sd = get(r.quantity + "_sd");
        r.p05 = get(r.quantity + "_p05");
        r.p95 = get(r.quantity + "_p95");
        rows.push_back(r);
    }
    for (const auto& [k, v] : p.scalars) {
        if (k.rfind("share(", 0) != 0 || k.back() != ')') continue;
        const std::string body = k.substr(6, k.size() - 7);
        // величина — самое длинное имя, с которого начинается body и за которым идёт запятая
        UncertaintyRow* best = nullptr;
        for (auto& r : rows)
            if (body.rfind(r.quantity + ",", 0) == 0 && (!best || r.quantity.size() > best->quantity.size())) best = &r;
        if (best) best->shares.push_back({body.substr(best->quantity.size() + 1), v});
    }
    for (auto& r : rows)
        std::stable_sort(r.shares.begin(), r.shares.end(), [](const auto& a, const auto& b) { return a.second > b.second; });
    return rows;
}

// ---------------- построение документа ----------------

namespace {

struct Builder {
    const ReportInput& in;
    const ReportOptions& opt;
    ReportDocument doc;

    void add(ReportBlock b) { doc.blocks.push_back(std::move(b)); }
    void addChart(ReportChart c) {
        if (opt.charts && chartHasData(c)) add(chartBlock(std::move(c)));
    }

    std::string today() const {
        if (!opt.date.empty()) return opt.date;
        std::time_t t = std::time(nullptr);
        std::tm tm{};
#ifdef _WIN32
        localtime_s(&tm, &t);
#else
        localtime_r(&t, &tm);
#endif
        char buf[32];
        std::strftime(buf, sizeof buf, "%Y-%m-%d", &tm);
        return buf;
    }

    void inputs() {
        const Aircraft& ac = *in.aircraft;
        add(heading("Исходные данные", 1));
        {
            ReportTable t;
            t.caption = "Аппарат и опорные величины";
            t.header = {"Параметр", "Значение"};
            t.numericColumns = false;
            t.rows = {{"Название", ac.name},
                      {"Редакция", ac.revision},
                      {"Схема", ac.configuration},
                      {"Опорная площадь S, м²", num(ac.refArea)},
                      {"САХ c_ref, м", num(ac.refChord)},
                      {"Размах b_ref, м", num(ac.refSpan)},
                      {"Точка моментов (x, y, z), м", num(ac.refPoint.x) + "; " + num(ac.refPoint.y) + "; " + num(ac.refPoint.z)}};
            if (!in.projectPath.empty()) t.rows.push_back({"Файл проекта", in.projectPath});
            add(tableBlock(t));
        }
        if (!ac.surfaces.empty()) {
            ReportTable t;
            t.caption = "Несущие поверхности";
            t.header = {"Поверхность", "Роль", "Сечений", "Размах, м", "Площадь, м²", "Удлинение", "Профили", "Рули"};
            for (const auto& s : ac.surfaces) {
                double span = 0, area = 0;
                surfaceSize(s, span, area);
                std::set<std::string> af;
                for (const auto& sec : s.sections) af.insert(sec.airfoil.name.empty() ? "—" : sec.airfoil.name);
                std::string afs, ctl;
                for (const auto& a : af) afs += (afs.empty() ? "" : ", ") + a;
                for (const auto& c : s.controls) ctl += (ctl.empty() ? "" : ", ") + c.name;
                t.rows.push_back({s.id, roleRu(s.role), std::to_string(s.sections.size()), num(span), num(area),
                                  area > 0 ? num(span * span / area) : "—", afs, ctl.empty() ? "—" : ctl});
            }
            add(tableBlock(t));
            add(para("Размах и площадь — по длине панелей в плоскости y–z (для V-оперения — вдоль панели), с зеркальной половиной."));
        }
        if (!ac.bodies.empty()) {
            ReportTable t;
            t.caption = "Тела";
            t.header = {"Тело", "Станций", "Длина, м", "Макс. ширина, м", "Макс. высота, м", "Поворачивается с"};
            for (const auto& b : ac.bodies) {
                double x0 = 1e300, x1 = -1e300, w = 0, h = 0;
                for (const auto& st : b.stations) {
                    x0 = std::min(x0, st.x);
                    x1 = std::max(x1, st.x);
                    w = std::max(w, 2 * st.halfWidth);
                    h = std::max(h, st.zTop - st.zBottom);
                }
                t.rows.push_back({b.id, std::to_string(b.stations.size()), b.stations.empty() ? "—" : num(x1 - x0), num(w), num(h),
                                  b.tiltWithRotor.empty() ? "—" : b.tiltWithRotor});
            }
            add(tableBlock(t));
        }
        if (!ac.rotors.empty()) {
            ReportTable t;
            t.caption = "Роторы";
            t.header = {"Ротор", "D, м", "Лопастей", "Шаг, дюйм", "Втулка (x; y; z), м", "Наклон, °", "Вращение", "Мотор", "Лопасть"};
            for (const auto& r : ac.rotors)
                t.rows.push_back({r.id, num(r.diameter), std::to_string(r.blades), r.pitchInch > 0 ? num(r.pitchInch) : "—",
                                  num(r.hub.x) + "; " + num(r.hub.y) + "; " + num(r.hub.z),
                                  num(r.tiltMinDeg) + " … " + num(r.tiltMaxDeg), r.spin > 0 ? "+1" : "−1",
                                  r.motorId.empty() ? "—" : r.motorId,
                                  r.blade.empty() ? "сгенерирована (калибровка MV 22.1×7.4)" : "задана, " + std::to_string(r.blade.size()) + " сечений"});
            add(tableBlock(t));
        }
        if (in.mass) {
            const auto& m = *in.mass;
            ReportTable t;
            t.caption = "Массы и центровка (крейсерское положение узлов)";
            t.header = {"Параметр", "Значение"};
            t.rows = {{"Масса, кг", num(m.mass)},
                      {"ЦТ x, м", num(m.cg.x)},
                      {"ЦТ y, м", num(m.cg.y)},
                      {"ЦТ z, м", num(m.cg.z)},
                      {"ЦТ, % САХ", num(m.cgPercentMac, 4)},
                      {"Ixx, кг·м²", num(m.inertia[0][0])},
                      {"Iyy, кг·м²", num(m.inertia[1][1])},
                      {"Izz, кг·м²", num(m.inertia[2][2])},
                      {"Ixz, кг·м²", num(m.inertia[0][2])}};
            for (const auto& [g, v] : m.massByGroup) t.rows.push_back({"группа " + g + ", кг", num(v)});
            add(tableBlock(t));
        }
    }

    void caseSetup(const CaseResult& r, const RunCase* rc, const SolverInfo* si) {
        add(heading("Настройка", 3));
        ReportTable t;
        t.caption = "Решатель и рабочая точка";
        t.header = {"Параметр", "Значение"};
        t.numericColumns = false;
        t.rows.push_back({"Решатель", r.solverId + (si ? " — " + si->displayName : "")});
        if (si) {
            t.rows.push_back({"Метод", si->method});
            if (!si->version.empty()) t.rows.push_back({"Версия решателя", si->version});
        }
        if (rc) {
            const auto& b = rc->base;
            if (!b.label.empty()) t.rows.push_back({"Подпись режима", b.label});
            t.rows.push_back({"V∞, м/с", num(b.airspeed)});
            t.rows.push_back({"α, °", num(b.alphaDeg)});
            t.rows.push_back({"β, °", num(b.betaDeg)});
            t.rows.push_back({"Высота, м; ρ, кг/м³", num(b.altitude) + "; " + num(b.atm.rho)});
            if (b.heightAboveGround >= 0) t.rows.push_back({"Высота над землёй, м", num(b.heightAboveGround)});
            if (b.omega.x != 0 || b.omega.y != 0 || b.omega.z != 0)
                t.rows.push_back({"p; q; r, рад/с", num(b.omega.x) + "; " + num(b.omega.y) + "; " + num(b.omega.z)});
            if (b.windSpeed != 0) t.rows.push_back({"Ветер, м/с; направление, °", num(b.windSpeed) + "; " + num(b.windDirDeg)});
            for (const auto& [k, v] : b.controlsDeg) t.rows.push_back({"Руль " + k + ", °", num(v)});
            for (const auto& [k, s] : b.rotors) {
                std::string v = "наклон " + num(s.tiltDeg) + "°";
                if (s.rpm != 0) v += ", " + num(s.rpm) + " об/мин";
                if (s.thrustN != 0) v += ", тяга-цель " + num(s.thrustN) + " Н";
                if (s.collectiveDeg != 0) v += ", коллектив " + num(s.collectiveDeg) + "°";
                if (!s.enabled) v += ", ОТКЛЮЧЁН";
                t.rows.push_back({"Ротор " + k, v});
            }
            for (size_t i = 0; i < rc->sweeps.size(); ++i) {
                const auto& s = rc->sweeps[i];
                t.rows.push_back({i == 0 ? "Серия (внешняя)" : "Серия (вложенная)",
                                  sweepParamRu(s) + ": " + num(s.from) + " … " + num(s.to) + ", шаг " + num(s.step)});
            }
            if (rc->trim) t.rows.push_back({"Балансировка", "да"});
        }
        add(tableBlock(t));
        if (rc && (!rc->options.empty() || (si && !si->options.empty()))) {
            ReportTable o;
            o.caption = "Параметры решателя";
            o.header = {"Ключ", "Подпись", "Значение", "По умолчанию"};
            o.numericColumns = false;
            std::set<std::string> seen;
            if (si)
                for (const auto& op : si->options) {
                    auto it = rc->options.find(op.key);
                    const std::string v = it == rc->options.end() ? op.defaultValue : it->second;
                    o.rows.push_back({op.key, op.label, v, op.defaultValue});
                    o.rowClass.push_back(it != rc->options.end() && it->second != op.defaultValue ? 2 : 0);
                    seen.insert(op.key);
                }
            for (const auto& [k, v] : rc->options)
                if (!seen.count(k)) {
                    o.rows.push_back({k, "", v, ""});
                    o.rowClass.push_back(2);
                }
            add(tableBlock(o));
            add(para("Выделены параметры, заданные не по умолчанию."));
        }
    }

    void messages(const CaseResult& r) {
        std::vector<std::pair<int, std::string>> msgs;
        std::set<std::string> seen;
        auto put = [&](const Message& m, const std::string& where) {
            if (m.level == Message::Level::Info) return;
            const std::string key = m.text;
            if (!seen.insert(key).second) return;
            msgs.push_back({m.level == Message::Level::Error ? 2 : 1, m.text + where});
        };
        for (const auto& m : r.messages) put(m, "");
        for (size_t i = 0; i < r.points.size(); ++i)
            for (const auto& m : r.points[i].messages) put(m, " (точка " + std::to_string(i + 1) + ")");
        for (const auto& [sev, t] : msgs) {
            add(note(t, sev));
            if (sev == 2) ++doc.errors; else ++doc.warnings;
        }
    }

    // X серии и группировка по внешнему параметру
    struct Axis { std::string label; std::vector<double> x; std::vector<int> group; std::vector<std::string> groupName; };
    Axis axisOf(const CaseResult& r, const RunCase* rc) {
        Axis a;
        const size_t n = r.points.size();
        a.x.resize(n);
        a.group.assign(n, 0);
        if (rc && !rc->sweeps.empty()) {
            size_t n1 = 1;
            if (rc->sweeps.size() > 1) {
                const Sweep& s1 = rc->sweeps[1];  // как sweepCount ядра
                if (s1.step != 0 && std::isfinite(s1.step)) n1 = size_t(std::floor((s1.to - s1.from) / s1.step + 1e-9)) + 1;
                if (n1 == 0) n1 = 1;
            }
            const Sweep& sx = rc->sweeps.size() > 1 ? rc->sweeps[1] : rc->sweeps[0];
            a.label = sweepParamRu(sx);
            for (size_t i = 0; i < n; ++i) {
                const size_t outer = i / n1, inner = i % n1;
                a.x[i] = sweepValue(sx, r.points[i], rc->sweeps.size() > 1 ? inner : outer);
                if (rc->sweeps.size() > 1) {
                    a.group[i] = int(outer);
                    if (a.groupName.size() <= outer)
                        a.groupName.push_back(sweepParamRu(rc->sweeps[0]) + " = " +
                                              num(sweepValue(rc->sweeps[0], r.points[i], outer), 4));
                }
            }
        } else {
            a.label = "точка";
            for (size_t i = 0; i < n; ++i) a.x[i] = double(i + 1);
        }
        if (a.groupName.empty()) a.groupName.push_back("");
        return a;
    }

    ReportChart seriesChart(const CaseResult& r, const Axis& a, const std::string& caption, const std::string& yLabel,
                            const std::function<std::optional<double>(const PointResult&)>& f) {
        ReportChart c;
        c.caption = caption;
        c.xLabel = a.label;
        c.yLabel = yLabel;
        const int ng = std::min<int>(int(a.groupName.size()), kMaxSeries);
        c.series.resize(size_t(ng));
        for (int g = 0; g < ng; ++g) c.series[size_t(g)].name = a.groupName[size_t(g)];
        for (size_t i = 0; i < r.points.size(); ++i) {
            if (a.group[i] >= ng) continue;
            auto& s = c.series[size_t(a.group[i])];
            auto v = r.points[i].status == Status::Ok || r.points[i].status == Status::NotConverged ? f(r.points[i]) : std::nullopt;
            s.x.push_back(a.x[i]);
            s.y.push_back(v ? *v : kNaN);
        }
        for (auto& s : c.series) s.markers = s.x.size() <= 2;
        return c;
    }

    void pointTable(const CaseResult& r) {
        // столбцы: условия + посчитанные коэффициенты + производные + мощность
        struct Col { std::string name; std::function<std::optional<double>(const PointResult&)> f; };
        std::vector<Col> cols{{"V, м/с", [](const PointResult& p) { return std::optional<double>(p.condition.airspeed); }},
                              {"α, °", [](const PointResult& p) { return std::optional<double>(p.condition.alphaDeg); }},
                              {"β, °", [](const PointResult& p) { return std::optional<double>(p.condition.betaDeg); }}};
        using B = Coefficients::Bit;
        struct CD { const char* n; B b; double Coefficients::* m; };
        for (const CD& c : {CD{"CL", B::kCL, &Coefficients::CL}, CD{"CD", B::kCD, &Coefficients::CD}, CD{"CY", B::kCY, &Coefficients::CY},
                            CD{"Cl", B::kCl, &Coefficients::Cl}, CD{"Cm", B::kCm, &Coefficients::Cm}, CD{"Cn", B::kCn, &Coefficients::Cn},
                            CD{"CDi", B::kCDi, &Coefficients::CDi}, CD{"CDp", B::kCDp, &Coefficients::CDp}}) {
            bool any = false;
            for (const auto& p : r.points) any = any || coeffShown(p, c.b, p.coeffs.*(c.m));
            if (any) cols.push_back({c.n, [c](const PointResult& p) { return quantityValue(p, c.n); }});
        }
        bool deriv = false, rotors = false;
        for (const auto& p : r.points) { deriv = deriv || p.derivatives.has_value(); rotors = rotors || !p.rotors.empty(); }
        if (deriv)
            for (const char* n : {"CLa_rad", "Cma_rad", "Cnb_rad", "Clb_rad", "Xnp_m", "SM_mac"})
                cols.push_back({n, [n](const PointResult& p) { return quantityValue(p, n); }});
        if (rotors) {
            cols.push_back({"ΣT роторов, Н", [](const PointResult& p) -> std::optional<double> {
                                if (p.rotors.empty()) return std::nullopt;
                                double s = 0;
                                for (const auto& x : p.rotors) s += x.thrust;
                                return s;
                            }});
            cols.push_back({"ΣP на валу, Вт", [](const PointResult& p) -> std::optional<double> {
                                if (p.rotors.empty()) return std::nullopt;
                                double s = 0;
                                for (const auto& x : p.rotors) s += x.power;
                                return s;
                            }});
        }
        if (cols.size() <= 3 && r.points.size() <= 1) return;  // одни условия одной точки — уже в настройке
        ReportTable t;
        t.caption = "Результаты по точкам";
        t.header = {"№", "Статус"};
        for (const auto& c : cols) t.header.push_back(c.name);
        const size_t n = std::min(r.points.size(), size_t(std::max(1, opt.maxTableRows)));
        for (size_t i = 0; i < n; ++i) {
            const auto& p = r.points[i];
            std::vector<std::string> row{std::to_string(i + 1), statusRu(p.status)};
            for (const auto& c : cols) {
                auto v = c.f(p);
                row.push_back(v ? num(*v) : "—");
            }
            t.rows.push_back(row);
            t.rowClass.push_back(p.status == Status::Ok ? 0 : p.status == Status::NotConverged ? 2 : 3);
        }
        add(tableBlock(t));
        if (n < r.points.size())
            add(para("Показаны первые " + std::to_string(n) + " из " + std::to_string(r.points.size()) +
                     " точек; полная таблица — экспорт CSV."));
    }

    void derivativesTable(const PointResult& p, size_t idx) {
        if (!p.derivatives) return;
        const auto& d = *p.derivatives;
        ReportTable t;
        t.caption = "Производные устойчивости, точка " + std::to_string(idx + 1) + " (1/рад, относительно ЦТ)";
        t.header = {"Величина", "Значение", "Величина", "Значение"};
        t.rows = {{"CLα", num(d.CLa), "CLq", num(d.CLq)},  {"Cmα", num(d.Cma), "Cmq", num(d.Cmq)},
                  {"CYβ", num(d.CYb), "Clp", num(d.Clp)},  {"Clβ", num(d.Clb), "Cnr", num(d.Cnr)},
                  {"Cnβ", num(d.Cnb), "Clr", num(d.Clr)},  {"x НФ, м", num(d.neutralPointX), "Cnp", num(d.Cnp)},
                  {"Запас, % САХ", num(d.staticMarginMac * 100, 4), "", ""}};
        t.rowClass.assign(t.rows.size(), 0);
        if (d.staticMarginMac < 0) t.rowClass.back() = 3;
        add(tableBlock(t));
        if (!d.dControl.empty()) {
            ReportTable c;
            c.caption = "Эффективность рулей, точка " + std::to_string(idx + 1) + " (1/рад)";
            c.header = {"Руль", "∂CL/∂δ", "∂CD/∂δ", "∂CY/∂δ", "∂Cl/∂δ", "∂Cm/∂δ", "∂Cn/∂δ"};
            for (const auto& [n, k] : d.dControl)
                c.rows.push_back({n, num(k.CL), num(k.CD), num(k.CY), num(k.Cl), num(k.Cm), num(k.Cn)});
            add(tableBlock(c));
        }
    }

    void rotorsTable(const PointResult& p, size_t idx) {
        if (p.rotors.empty()) return;
        ReportTable t;
        t.caption = "Роторы, точка " + std::to_string(idx + 1);
        t.header = {"Ротор", "n, об/мин", "T, Н", "Q, Н·м", "P, Вт", "CT", "CP", "J", "η", "FM", "M конца", "V струи, м/с"};
        for (const auto& r : p.rotors)
            t.rows.push_back({r.rotorId, num(r.rpm), num(r.thrust), num(r.torque), num(r.power), num(r.CT), num(r.CP),
                              num(r.advanceRatio), num(r.efficiency), num(r.figureOfMerit), num(r.tipMach), num(r.slipstreamVelocity)});
        add(tableBlock(t));
        ReportChart c;
        c.caption = "Тяга по радиусу, точка " + std::to_string(idx + 1);
        c.xLabel = "r/R";
        c.yLabel = "dT/dr, Н/м";
        for (const auto& r : p.rotors) {
            if (int(c.series.size()) >= kMaxSeries) break;
            ReportSeries s;
            s.name = r.rotorId;
            for (size_t i = 0; i < r.rR.size() && i < r.dTdr.size(); ++i) { s.x.push_back(r.rR[i]); s.y.push_back(r.dTdr[i]); }
            c.series.push_back(s);
        }
        addChart(c);
    }

    void spanCharts(const PointResult& p, size_t idx, bool structural) {
        if (p.spanLoads.empty()) return;
        const std::string at = ", точка " + std::to_string(idx + 1);
        std::vector<SpanQuantity> qs{SpanQuantity::Cl};
        if (structural) qs.insert(qs.end(), {SpanQuantity::Shear, SpanQuantity::Bending, SpanQuantity::Torsion});
        for (SpanQuantity q : qs) {
            ReportChart c = spanLoadChart(p, q);
            c.caption += at;
            addChart(c);
        }
    }

    void lineCharts(const PointResult& p, size_t idx) {
        const std::string at = ", точка " + std::to_string(idx + 1);
        auto put = [&](ReportChart c) {
            c.caption += at;
            addChart(c);
        };
        put(vnChart(p));
        put(noiseSpectrumChart(p));
        put(trajectoryChart(p));
        const auto names = timeSeriesNames(p);
        for (size_t i = 0; i < names.size() && i < 12; ++i) put(timeSeriesChart(p, {names[i]}));
        put(noiseDirectivityChart(p));
    }

    void scalarsTable(const PointResult& p, size_t idx, bool uncertainty) {
        ReportTable t;
        t.caption = "Прочие величины, точка " + std::to_string(idx + 1);
        t.header = {"Величина", "Значение"};
        int n = 0, skipped = 0;
        static const char* const statSuffix[] = {"_nominal", "_mean", "_sd", "_p05", "_p95"};
        for (const auto& [k, v] : p.scalars) {
            if (isUncertaintyKey(k)) continue;
            if (uncertainty) {
                bool stat = false;
                for (const char* s : statSuffix) {
                    const std::string ss = s;
                    stat = stat || (k.size() > ss.size() && k.compare(k.size() - ss.size(), ss.size(), ss) == 0);
                }
                if (stat) continue;
            }
            if (k.rfind("noise_OASPL_dB_phi", 0) == 0) continue;  // на графике направленности
            if (n >= opt.maxScalars) { ++skipped; continue; }
            t.rows.push_back({k, num(v)});
            ++n;
        }
        if (t.rows.empty()) return;
        add(tableBlock(t));
        if (skipped) add(para("Ещё " + std::to_string(skipped) + " величин — в экспорте CSV."));
    }

    // Таблицы решателя uncertainty: номинал, σ, p05–p95, главный вклад; доли дисперсии.
    void uncertaintyTables(const PointResult& p, const std::string& caseId) {
        const auto rows = uncertaintyRows(p);
        if (rows.empty()) return;
        std::vector<std::string> inputs;
        for (const auto& r : rows)
            for (const auto& [inp, s] : r.shares)
                if (std::find(inputs.begin(), inputs.end(), inp) == inputs.end()) inputs.push_back(inp);
        ReportTable t;
        t.caption = "Разброс величин (" + caseId + ")";
        t.header = {"Величина", "Номинал", "Среднее", "σ", "σ/|номинал|", "p05", "p95", "Главный вклад"};
        for (const auto& r : rows) {
            const std::string main = r.shares.empty() ? "—" : r.shares[0].first + " (" + pct(r.shares[0].second, 2) + ")";
            t.rows.push_back({r.quantity, num(r.nominal), num(r.mean), num(r.sd), r.nominal != 0 ? pct(r.sd / std::abs(r.nominal), 2) : "—",
                              num(r.p05), num(r.p95), main});
        }
        add(tableBlock(t));
        if (!inputs.empty() && inputs.size() <= 14) {
            ReportTable s;
            s.caption = "Доли дисперсии по входам, %";
            s.header = {"Величина"};
            for (const auto& i : inputs) s.header.push_back(i);
            for (const auto& r : rows) {
                std::vector<std::string> row{r.quantity};
                for (const auto& i : inputs) {
                    auto it = std::find_if(r.shares.begin(), r.shares.end(), [&](const auto& x) { return x.first == i; });
                    row.push_back(it == r.shares.end() ? "—" : num(it->second * 100, 3));
                }
                s.rows.push_back(row);
            }
            add(tableBlock(s));
        }
        // погрешности производных от шума
        std::vector<std::vector<std::string>> rough;
        for (const auto& [k, v] : p.scalars)
            if (k.rfind("relerr(", 0) == 0 && v > 0.2) rough.push_back({k.substr(7, k.size() - 8), pct(v, 2)});
        if (!rough.empty()) {
            ReportTable r;
            r.caption = "Производные с погрешностью от шума больше 20 % (95 %)";
            r.header = {"Производная", "Погрешность"};
            r.rows = rough;
            r.rowClass.assign(rough.size(), 2);
            add(tableBlock(r));
        }
        ++doc.uncertaintyCases;
    }
    void caseSection(const CaseResult& r, int n) {
        const RunCase* rc = findCase(in.cases, r.caseId);
        const SolverInfo* si = findSolver(in.solvers, r.solverId);
        (void)n;
        add(heading("Случай «" + r.caseId + "»" + (rc && !rc->base.label.empty() ? " — " + rc->base.label : ""), 2));
        caseSetup(r, rc, si);

        add(heading("Решение", 3));
        size_t ok = 0;
        for (const auto& p : r.points) ok += p.status == Status::Ok;
        add(para("Статус: " + statusRu(r.status) + ". Точек: " + std::to_string(r.points.size()) + ", из них сошлось " +
                 std::to_string(ok) + ". Время счёта " + num(r.wallTimeSec, 3) + " с."));
        if (r.status != Status::Ok) add(note("Случай завершился со статусом «" + statusRu(r.status) + "»: результаты ниже неполные.", 2));
        if (ok < r.points.size())
            add(note("Несошедшиеся точки (" + std::to_string(r.points.size() - ok) +
                         ") в выводах не используются: часто они лежат за срывом.", 1));
        messages(r);

        if (r.points.empty()) return;
        add(heading("Результаты", 3));
        pointTable(r);
        const Axis ax = axisOf(r, rc);
        if (r.points.size() >= 2) {
            using B = Coefficients::Bit;
            struct CC { const char* n; B b; double Coefficients::* m; const char* cap; };
            const CC cc[] = {{"CL", B::kCL, &Coefficients::CL, "Коэффициент подъёмной силы"},
                             {"CD", B::kCD, &Coefficients::CD, "Коэффициент сопротивления"},
                             {"Cm", B::kCm, &Coefficients::Cm, "Коэффициент момента тангажа"},
                             {"CY", B::kCY, &Coefficients::CY, "Коэффициент боковой силы"},
                             {"Cl", B::kCl, &Coefficients::Cl, "Коэффициент момента крена"},
                             {"Cn", B::kCn, &Coefficients::Cn, "Коэффициент момента рыскания"}};
            for (const CC& c : cc) {
                bool any = false;
                for (const auto& p : r.points) any = any || (coeffShown(p, c.b, p.coeffs.*(c.m)) && std::abs(p.coeffs.*(c.m)) > 1e-9);  // остаток округления — не график
                if (!any) continue;
                addChart(seriesChart(r, ax, std::string(c.cap) + " " + c.n, c.n, [&c](const PointResult& p) { return quantityValue(p, c.n); }));
            }
            // поляра CL(CD)
            bool polar = true;
            for (const auto& p : r.points) polar = polar && coeffShown(p, B::kCL, p.coeffs.CL) && coeffShown(p, B::kCD, p.coeffs.CD);
            if (polar && (!rc || rc->sweeps.empty() || rc->sweeps.back().param == Sweep::Param::Alpha)) {
                ReportChart c;
                c.caption = "Поляра CL(CD)";
                c.xLabel = "CD";
                c.yLabel = "CL";
                c.series.resize(std::min<size_t>(ax.groupName.size(), kMaxSeries));
                for (size_t g = 0; g < c.series.size(); ++g) c.series[g].name = ax.groupName[g];
                for (size_t i = 0; i < r.points.size(); ++i)
                    if (size_t(ax.group[i]) < c.series.size() && r.points[i].status == Status::Ok) {
                        c.series[size_t(ax.group[i])].x.push_back(r.points[i].coeffs.CD);
                        c.series[size_t(ax.group[i])].y.push_back(r.points[i].coeffs.CL);
                    }
                addChart(c);
            }
            bool rot = false;
            for (const auto& p : r.points) rot = rot || !p.rotors.empty();
            if (rot)
                addChart(seriesChart(r, ax, "Суммарная мощность роторов на валу", "ΣP, Вт", [](const PointResult& p) -> std::optional<double> {
                    if (p.rotors.empty()) return std::nullopt;
                    double s = 0;
                    for (const auto& x : p.rotors) s += x.power;
                    return s;
                }));
            bool deriv = false;
            for (const auto& p : r.points) deriv = deriv || p.derivatives.has_value();
            if (deriv)
                addChart(seriesChart(r, ax, "Запас продольной устойчивости", "запас, % САХ", [](const PointResult& p) -> std::optional<double> {
                    if (!p.derivatives) return std::nullopt;
                    return p.derivatives->staticMarginMac * 100;
                }));
        }
        // точка для подробностей: у loads — самая нагруженная по изгибу; иначе точка сверки с эталоном этого случая;
        // иначе сошедшаяся точка, ближайшая к базовому режиму случая (α, β, V); иначе первая сошедшаяся
        size_t det = 0;
        for (size_t i = 0; i < r.points.size(); ++i)
            if (r.points[i].status == Status::Ok) { det = i; break; }
        bool byRef = false;
        for (const auto& ref : in.references)
            if (ref.caseId == r.caseId && ref.point >= 0 && size_t(ref.point) < r.points.size()) {
                det = size_t(ref.point);
                byRef = true;
                break;
            }
        if (!byRef && rc) {
            double best = 1e300;
            for (size_t i = 0; i < r.points.size(); ++i) {
                if (r.points[i].status != Status::Ok) continue;
                const auto& c = r.points[i].condition;
                const double d = std::abs(c.alphaDeg - rc->base.alphaDeg) + std::abs(c.betaDeg - rc->base.betaDeg) +
                                 std::abs(c.airspeed - rc->base.airspeed);
                if (d < best - 1e-12) { best = d; det = i; }
            }
        }
        const bool structural = r.solverId == "loads";
        if (structural) {
            double best = -1;
            for (size_t i = 0; i < r.points.size(); ++i)
                for (const auto& sl : r.points[i].spanLoads)
                    for (double m : sl.bendingMoment)
                        if (std::abs(m) > best) { best = std::abs(m); det = i; }
            if (r.points.size() > 1) add(para("Подробно показана самая нагруженная точка по изгибающему моменту: " + std::to_string(det + 1) + "."));
        }
        const PointResult& pd = r.points[det];
        derivativesTable(pd, det);
        rotorsTable(pd, det);
        spanCharts(pd, det, structural);
        lineCharts(pd, det);
        if (r.solverId == "uncertainty") uncertaintyTables(pd, r.caseId);
        scalarsTable(pd, det, r.solverId == "uncertainty");
    }

    void comparisons() {
        add(heading("Сверка с эталонами", 1));
        add(para("Отклонение = наш − эталон; в процентах — от |эталона|. Совпадение с AVL показывает, что модель прочитана одинаково, "
                 "но не доказывает правильность метода: её подтверждают независимые эталоны (аналитика, XFOIL, продувки)."));
        if (in.references.empty()) {
            add(para("Эталоны не заданы. Файл эталонов (JSON) подключается в окне «Файл → Отчёт…» или ключом --refs в vtol_cli; "
                     "формат — в core/README.md."));
            return;
        }
        ReportTable t;
        t.caption = "Наш результат / эталон / отклонение";
        t.header = {"Случай", "Точка", "Величина", "Наш", "Эталон", "Отклонение", "Откл., %", "Допуск", "Вердикт", "Источник"};
        int pass = 0, fail = 0, miss = 0, mism = 0, noTol = 0;
        for (const auto& ref : in.references) {
            ReportComparison c = compare(ref, in.results, in.aircraft);
            doc.comparisons.push_back(c);
            std::string tol = "—";
            if (ref.tolerance >= 0) tol = ref.relative ? "±" + pct(ref.tolerance, 3) : "±" + num(ref.tolerance);
            std::string verdict;
            int cls = 0;
            switch (c.verdict) {
                case ReportComparison::Verdict::Pass: verdict = "в допуске"; cls = 1; ++pass; break;
                case ReportComparison::Verdict::Fail: verdict = "ВНЕ допуска"; cls = 3; ++fail; break;
                case ReportComparison::Verdict::NoTolerance: verdict = "без допуска"; ++noTol; break;
                case ReportComparison::Verdict::Missing: verdict = "не посчитано"; cls = 2; ++miss; break;
                case ReportComparison::Verdict::ConditionsMismatch: verdict = "условия не совпадают"; cls = 2; ++mism; break;
            }
            t.rows.push_back({c.ref.caseId.empty() ? "—" : c.ref.caseId, std::to_string(ref.point + 1), ref.quantity,
                              c.found ? num(c.ours) : "—", num(ref.value), c.found ? num(c.absDev) : "—",
                              c.found ? pct(c.relDev, 3) : "—", tol, verdict, ref.source});
            t.rowClass.push_back(cls);
        }
        conditionTables();
        add(tableBlock(t));
        doc.comparisonsPassed = pass;
        doc.comparisonsFailed = fail;
        doc.comparisonsMissing = miss;
        doc.comparisonsMismatched = mism;
        if (mism) {
            ++doc.warnings;
            add(note("Условия эталона не совпадают с нашим случаем: " + std::to_string(mism) + " из " +
                         std::to_string(in.references.size()) +
                         " сверок без вердикта (см. таблицу «Условия эталона»). Отклонение показано, но о точности оно ничего "
                         "не говорит: нужно пересчитать эталон при тех же условиях или задать тот же режим у нас.",
                     1));
        }
        if (noTol)
            add(para("«Без допуска» — допуск для величины не задан, показано только отклонение. Для малых перекрёстных производных "
                     "(Cnp, Clr и т. п.) отклонение в процентах не показательно: они малы и чувствительны к профильному сопротивлению."));
        if (fail) add(note("Вне допуска: " + std::to_string(fail) + " из " + std::to_string(in.references.size()) + ". Расхождение разбирается (ошибка у нас или ограничение метода эталона), а не подгоняется.", 2));
        if (miss) add(note("Не с чем сравнить: " + std::to_string(miss) + " из " + std::to_string(in.references.size()) +
                               " (величина не посчитана в указанной точке).", 1));
    }

    // Таблицы «условия эталона / наш случай» — по одной на файл эталона и точку
    void conditionTables() {
        std::set<std::tuple<const ReferenceConditions*, std::string, int>> done;
        for (const auto& ref : in.references) {
            if (!ref.conditions) continue;
            const CaseResult* cr = nullptr;
            for (const auto& r : in.results)
                if ((ref.caseId.empty() || r.caseId == ref.caseId) && ref.point >= 0 && size_t(ref.point) < r.points.size()) {
                    cr = &r;
                    break;
                }
            if (!cr || !done.insert({ref.conditions.get(), cr->caseId, ref.point}).second) continue;
            const auto rows = checkConditions(*ref.conditions, *in.aircraft, cr->points[size_t(ref.point)].condition);
            ReportTable t;
            t.caption = "Условия эталона: " + ref.conditions->source + " / наш случай «" + cr->caseId + "», точка " +
                        std::to_string(ref.point + 1);
            t.header = {"Величина", "Эталон", "Наш", "Разница", "Допуск", "Совпадает"};
            bool all = true;
            for (const auto& row : rows) {
                all = all && row.ok;
                t.rows.push_back({row.name, row.ref ? num(*row.ref) : "нет в файле", row.ours ? num(*row.ours) : "—",
                                  row.ref && row.ours ? num(*row.ours - *row.ref) : "—", row.tolerance, row.ok ? "да" : "НЕТ"});
                t.rowClass.push_back(row.ok ? 0 : 3);
            }
            if (!ref.conditions->configuration.empty()) {
                t.rows.push_back({"конфигурация (AVL)", ref.conditions->configuration, in.aircraft->name + " ред. " + in.aircraft->revision, "", "", "сверить вручную"});
                t.rowClass.push_back(0);
            }
            add(tableBlock(t));
            if (!all)
                add(note("Эталон " + ref.conditions->source + " посчитан при других условиях, чем случай «" + cr->caseId + "», точка " +
                             std::to_string(ref.point + 1) + ": вердикт по его величинам — «условия не совпадают».",
                         1));
        }
    }

    void findings() {
        add(heading("Предупреждения и замечания к конструкции", 1));
        std::vector<DesignFinding> all = in.review;
        std::set<std::string> seen;
        for (const auto& f : all) seen.insert(f.code + "|" + f.where);
        for (const auto& r : in.results)
            for (const auto& f : r.findings)
                if (seen.insert(f.code + "|" + f.where).second) all.push_back(f);
        if (all.empty()) {
            add(para("Замечаний нет. Это не значит «всё хорошо»: проверки работают только по посчитанным случаям "
                     "(нужны крейсер с производными и модами, висение, переход, отказ двигателя)."));
            return;
        }
        std::stable_sort(all.begin(), all.end(), [](const DesignFinding& a, const DesignFinding& b) { return a.severity > b.severity; });
        ReportTable t;
        t.caption = "Замечания (reviewDesign и решатели)";
        t.header = {"Важность", "Код", "Где", "Значение / порог", "Описание", "Что изменить"};
        t.numericColumns = false;
        for (const auto& f : all) {
            std::string vt = num(f.value) + " / " + num(f.threshold) + (f.unit.empty() ? "" : " " + f.unit);
            t.rows.push_back({severityRu(f.severity), f.code, f.where, vt, f.text, f.suggestion});
            t.rowClass.push_back(f.severity == DesignFinding::Severity::Critical ? 3 : f.severity == DesignFinding::Severity::Warning ? 2 : 0);
            if (f.severity == DesignFinding::Severity::Critical) ++doc.errors;
            else if (f.severity == DesignFinding::Severity::Warning) ++doc.warnings;
        }
        add(tableBlock(t));
    }

    void limits() {
        add(heading("Пределы применимости методов", 1));
        add(para("Для каждого решателя, результаты которого вошли в отчёт, — известные ограничения и погрешности "
                 "(physics/README.md, «Ограничения»; сверки — в тестах physics и tests/benchmarks)."));
        std::set<std::string> used;
        for (const auto& r : in.results) used.insert(r.solverId);
        if (used.count("coupled") || used.count("trim") || used.count("performance") || used.count("uncertainty") || used.count("loads") ||
            used.count("sim6dof"))
            used.insert("vlm");
        if (used.count("coupled") || used.count("trim") || used.count("noise") || used.count("performance")) used.insert("bemt");
        for (const auto& id : used) {
            auto l = methodLimits(id);
            ReportTable t;
            const SolverInfo* si = findSolver(in.solvers, id);
            t.caption = id + (si ? " — " + si->displayName : "");
            t.header = {"Ограничение"};
            t.numericColumns = false;
            if (l.empty()) t.rows.push_back({"Ограничения метода в отчёт не внесены — см. описание решателя."});
            for (auto& s : l) t.rows.push_back({s});
            add(tableBlock(t));
        }
    }

    void summary() {
        // вставляется после заголовка: считается в конце
        size_t pts = 0, ok = 0;
        for (const auto& r : in.results)
            for (const auto& p : r.points) { ++pts; ok += p.status == Status::Ok; }
        ReportTable t;
        t.caption = "Сводка";
        t.header = {"Показатель", "Значение"};
        t.rows = {{"Случаев в отчёте", std::to_string(in.results.size())},
                  {"Точек всего / сошлось", std::to_string(pts) + " / " + std::to_string(ok)},
                  {"Сверок в допуске / вне / не посчитано / условия не совпадают",
                   std::to_string(doc.comparisonsPassed) + " / " + std::to_string(doc.comparisonsFailed) + " / " +
                       std::to_string(doc.comparisonsMissing) + " / " + std::to_string(doc.comparisonsMismatched)},
                  {"Предупреждений", std::to_string(doc.warnings)},
                  {"Ошибок и критичных замечаний", std::to_string(doc.errors)},
                  {"Оценка погрешности (uncertainty)", doc.uncertaintyCases ? "есть, случаев: " + std::to_string(doc.uncertaintyCases) : "не выполнялась"}};
        t.rowClass = {0, ok < pts ? 2 : 0, doc.comparisonsFailed ? 3 : (doc.comparisonsMismatched ? 2 : (doc.comparisonsPassed ? 1 : 0)), doc.warnings ? 2 : 0,
                      doc.errors ? 3 : 0, doc.uncertaintyCases ? 0 : 2};
        std::vector<ReportBlock> head{heading("Сводка", 1), tableBlock(t)};
        if (!doc.uncertaintyCases)
            head.push_back(note("Погрешность результатов не оценивалась. Запустите решатель «Чувствительность и неопределённость» "
                                "(uncertainty), чтобы получить разброс запаса устойчивости и мощности.", 1));
        doc.blocks.insert(doc.blocks.begin(), head.begin(), head.end());
    }

    void run() {
        if (!in.aircraft) throw std::runtime_error("отчёт: не задан аппарат");
        doc.title = opt.title;
        doc.program = opt.programVersion;
        const Aircraft& ac = *in.aircraft;
        doc.subtitle = ac.name + (ac.revision.empty() ? "" : ", ред. " + ac.revision) + " · " + today() + " · " + opt.programVersion;
        inputs();
        add(heading("Расчётные случаи", 1));
        if (in.results.empty()) add(para("Посчитанных случаев нет."));
        int n = 1;
        for (const auto& r : in.results) caseSection(r, n++);
        comparisons();
        findings();
        limits();
        summary();
    }
};

}  // namespace

ReportDocument buildReport(const ReportInput& in, const ReportOptions& opt) {
    Builder b{in, opt, {}};
    b.run();
    return std::move(b.doc);
}

// ---------------- SVG ----------------

std::vector<double> niceTicks(double lo, double hi, int maxTicks) {
    std::vector<double> t;
    if (!std::isfinite(lo) || !std::isfinite(hi) || maxTicks < 1) return t;
    if (hi < lo) std::swap(lo, hi);
    if (hi - lo <= 0) {
        t.push_back(lo);
        return t;
    }
    const double raw = (hi - lo) / maxTicks;
    const double mag = std::pow(10.0, std::floor(std::log10(raw)));
    double step = mag;
    for (double m : {1.0, 2.0, 5.0, 10.0})
        if (m * mag >= raw * (1 - 1e-9)) { step = m * mag; break; }
    const double first = std::ceil(lo / step - 1e-9) * step;
    for (double v = first; v <= hi + step * 1e-9; v += step) t.push_back(std::abs(v) < step * 1e-9 ? 0.0 : v);
    return t;
}

std::string chartSvg(const ReportChart& c, int W, int H) {
    const double ml = 64, mr = 16, mt = 14, mb = 44;
    // легенда снизу, если серий ≥ 2
    int named = 0;
    for (const auto& s : c.series) named += !s.name.empty();
    const bool legend = c.series.size() >= 2 && named > 0;
    const double legendH = legend ? 18.0 * double((c.series.size() + 2) / 3) : 0;
    const double pw = W - ml - mr, ph = H - mt - mb - legendH;
    double x0 = 1e300, x1 = -1e300, y0 = 1e300, y1 = -1e300;
    for (const auto& s : c.series)
        for (size_t i = 0; i < s.x.size() && i < s.y.size(); ++i) {
            if (!std::isfinite(s.x[i]) || !std::isfinite(s.y[i]) || (c.logX && s.x[i] <= 0)) continue;
            const double x = c.logX ? std::log10(s.x[i]) : s.x[i];
            x0 = std::min(x0, x); x1 = std::max(x1, x);
            y0 = std::min(y0, s.y[i]); y1 = std::max(y1, s.y[i]);
        }
    std::ostringstream o;
    o << "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 " << W << ' ' << H << "\" width=\"" << W << "\" height=\"" << H
      << "\" font-family=\"Segoe UI, Arial, sans-serif\" font-size=\"11\" role=\"img\"><title>" << esc(c.caption) << "</title>"
      << "<rect width=\"100%\" height=\"100%\" fill=\"#ffffff\"/>";
    if (x0 > x1) {
        o << "<text x=\"" << W / 2 << "\" y=\"" << H / 2 << "\" text-anchor=\"middle\" fill=\"#666666\">нет данных</text></svg>";
        return o.str();
    }
    if (x1 - x0 <= 0) { x0 -= 0.5; x1 += 0.5; }
    if (y1 - y0 <= 0) { const double d = std::max(std::abs(y0) * 0.05, 1e-6); y0 -= d; y1 += d; }
    else { const double d = (y1 - y0) * 0.05; y0 -= d; y1 += d; }
    auto X = [&](double x) { return ml + (x - x0) / (x1 - x0) * pw; };
    auto Y = [&](double y) { return c.invertY ? mt + (y - y0) / (y1 - y0) * ph : mt + (y1 - y) / (y1 - y0) * ph; };
    // сетка и подписи осей (вспомогательные цвета, текст — цветом текста)
    std::vector<double> xt;
    if (c.logX) {
        for (int e = int(std::floor(x0)); e <= int(std::ceil(x1)); ++e)
            if (e >= x0 - 1e-9 && e <= x1 + 1e-9) xt.push_back(e);
        if (xt.size() < 2) xt = niceTicks(x0, x1, 5);
    } else {
        xt = niceTicks(x0, x1, std::max(2, int(pw / 80)));
    }
    const auto yt = niceTicks(y0, y1, std::max(2, int(ph / 40)));
    for (double v : yt) {
        o << "<line x1=\"" << numDot(ml) << "\" x2=\"" << numDot(ml + pw) << "\" y1=\"" << numDot(Y(v)) << "\" y2=\"" << numDot(Y(v))
          << "\" stroke=\"#e6e6e6\" stroke-width=\"1\"/>";
        o << "<text x=\"" << numDot(ml - 6) << "\" y=\"" << numDot(Y(v) + 4) << "\" text-anchor=\"end\" fill=\"#666666\">" << esc(num(v, 4))
          << "</text>";
    }
    for (double v : xt) {
        o << "<line x1=\"" << numDot(X(v)) << "\" x2=\"" << numDot(X(v)) << "\" y1=\"" << numDot(mt) << "\" y2=\"" << numDot(mt + ph)
          << "\" stroke=\"#e6e6e6\" stroke-width=\"1\"/>";
        o << "<text x=\"" << numDot(X(v)) << "\" y=\"" << numDot(mt + ph + 15) << "\" text-anchor=\"middle\" fill=\"#666666\">"
          << esc(c.logX ? num(std::pow(10.0, v), 4) : num(v, 4)) << "</text>";
    }
    if (y0 < 0 && y1 > 0)
        o << "<line x1=\"" << numDot(ml) << "\" x2=\"" << numDot(ml + pw) << "\" y1=\"" << numDot(Y(0)) << "\" y2=\"" << numDot(Y(0))
          << "\" stroke=\"#9c9c9c\" stroke-width=\"1\"/>";
    o << "<rect x=\"" << numDot(ml) << "\" y=\"" << numDot(mt) << "\" width=\"" << numDot(pw) << "\" height=\"" << numDot(ph)
      << "\" fill=\"none\" stroke=\"#9c9c9c\" stroke-width=\"1\"/>";
    o << "<text x=\"" << numDot(ml + pw / 2) << "\" y=\"" << numDot(mt + ph + 32) << "\" text-anchor=\"middle\" fill=\"#191919\">"
      << esc(c.xLabel) << "</text>";
    o << "<text transform=\"translate(14 " << numDot(mt + ph / 2) << ") rotate(-90)\" text-anchor=\"middle\" fill=\"#191919\">" << esc(c.yLabel)
      << "</text>";
    // серии: линии 2px, маркеры ≥ 8px с подсказкой (title) — наведение показывает значение
    for (size_t k = 0; k < c.series.size() && k < size_t(kMaxSeries); ++k) {
        const auto& s = c.series[k];
        const char* col = kSeriesColors[k];
        std::string path;
        bool pen = false;
        for (size_t i = 0; i < s.x.size() && i < s.y.size(); ++i) {
            const bool ok = std::isfinite(s.x[i]) && std::isfinite(s.y[i]) && !(c.logX && s.x[i] <= 0);
            if (!ok) { pen = false; continue; }
            const double x = X(c.logX ? std::log10(s.x[i]) : s.x[i]), y = Y(s.y[i]);
            path += (pen ? " L" : " M") + numDot(x, 7) + " " + numDot(y, 7);
            pen = true;
        }
        if (!s.markers && !path.empty())
            o << "<path d=\"" << path << "\" fill=\"none\" stroke=\"" << col << "\" stroke-width=\"2\" stroke-linejoin=\"round\"/>";
        const bool fewPts = s.x.size() <= 40;
        if (s.markers || fewPts)
            for (size_t i = 0; i < s.x.size() && i < s.y.size(); ++i) {
                if (!std::isfinite(s.x[i]) || !std::isfinite(s.y[i]) || (c.logX && s.x[i] <= 0)) continue;
                const double x = X(c.logX ? std::log10(s.x[i]) : s.x[i]), y = Y(s.y[i]);
                o << "<circle cx=\"" << numDot(x, 7) << "\" cy=\"" << numDot(y, 7) << "\" r=\"" << (s.markers ? 4 : 3) << "\" fill=\"" << col
                  << "\" stroke=\"#ffffff\" stroke-width=\"2\"><title>" << esc((s.name.empty() ? "" : s.name + ": ") + c.xLabel + " = " +
                                                                              num(s.x[i]) + ", " + c.yLabel + " = " + num(s.y[i]))
                  << "</title></circle>";
            }
    }
    if (legend) {
        for (size_t k = 0; k < c.series.size() && k < size_t(kMaxSeries); ++k) {
            const double lx = ml + double(k % 3) * (pw / 3), ly = H - legendH + 18.0 * double(k / 3) + 4;
            o << "<rect x=\"" << numDot(lx) << "\" y=\"" << numDot(ly) << "\" width=\"14\" height=\"4\" rx=\"2\" fill=\"" << kSeriesColors[k]
              << "\"/>";
            o << "<text x=\"" << numDot(lx + 20) << "\" y=\"" << numDot(ly + 5) << "\" fill=\"#191919\">" << esc(c.series[k].name) << "</text>";
        }
    }
    o << "</svg>";
    return o.str();
}

// ---------------- HTML ----------------

namespace {
// Ячейка «число» (выравнивается вправо): цифра, знак, «—» или число с единицей/процентом.
bool numericCell(const std::string& c) {
    if (c.empty()) return false;
    if (c == "—") return true;
    const unsigned char f = static_cast<unsigned char>(c[0]);
    if (std::isdigit(f)) return c.find_first_of("abcdefghijklmnopqrstuvwxyz_") == std::string::npos || c.find("e-") != std::string::npos ||
                                c.find("e+") != std::string::npos;
    if (c.rfind("−", 0) == 0 || c.rfind("±", 0) == 0) return c.size() > 3 && (std::isdigit(static_cast<unsigned char>(c[c.rfind("−", 0) == 0 ? 3 : 2])) != 0);
    return false;
}
}  // namespace

std::string renderHtml(const ReportDocument& doc, const HtmlOptions& ho) {
    std::ostringstream o;
    const bool rt = ho.richTextSubset;
    o << "<!DOCTYPE html>\n<html lang=\"ru\"><head><meta charset=\"utf-8\"><title>" << esc(doc.title) << "</title>\n";
    if (!rt) {
        o << "<style>\n"
             "body{font-family:'Segoe UI',Arial,sans-serif;color:#191919;margin:24px auto;max-width:1100px;padding:0 16px;font-size:14px}\n"
             "h1{font-size:22px;border-bottom:2px solid #257de0;padding-bottom:4px;margin-top:32px}\n"
             "h2{font-size:18px;margin-top:28px}h3{font-size:15px;margin-top:18px;color:#333}\n"
             ".title{font-size:28px;font-weight:600;margin:0}.sub{color:#666;margin:4px 0 16px}\n"
             "table{border-collapse:collapse;margin:8px 0 14px;font-size:13px}caption{text-align:left;font-weight:600;padding:4px 0}\n"
             "th,td{border:1px solid #d0d0d0;padding:3px 8px;vertical-align:top}th{background:#f2f5f9;text-align:left}\n"
             "td.n{text-align:right;font-variant-numeric:tabular-nums;white-space:nowrap}\n"
             "tr.c1 td{background:#e7f6ea}tr.c2 td{background:#fff4dc}tr.c3 td{background:#fde4e4}\n"
             ".note{border-left:4px solid #257de0;background:#f2f7fd;padding:6px 10px;margin:8px 0}\n"
             ".note.s1{border-color:#fbb315;background:#fff8e6}.note.s2{border-color:#dc3c3d;background:#fdecec}\n"
             "figure{margin:10px 0 18px}figcaption{font-weight:600;font-size:13px;margin-bottom:2px}\n"
             ".charts{display:grid;grid-template-columns:repeat(auto-fill,minmax(480px,1fr));gap:4px 20px}\n"
             ".charts svg{width:100%;height:auto}\n"
             "nav ol{columns:2}@media print{body{margin:0;max-width:none}figure,table{page-break-inside:avoid}h1{page-break-before:auto}}\n"
             "</style>\n";
    }
    o << "</head><body>\n";
    o << (rt ? "<h1>" : "<p class=\"title\">") << esc(doc.title) << (rt ? "</h1>" : "</p>") << "\n";
    o << (rt ? "<p><i>" : "<p class=\"sub\">") << esc(doc.subtitle) << (rt ? "</i></p>" : "</p>") << "\n";
    // оглавление по заголовкам 1 уровня
    if (!rt) {
        o << "<nav><b>Содержание</b><ol>";
        int h = 0;
        for (const auto& b : doc.blocks)
            if (b.kind == ReportBlock::Kind::Heading && b.level <= 2)
                o << "<li" << (b.level == 2 ? " style=\"list-style:none;margin-left:12px\"" : "") << "><a href=\"#h" << h++ << "\">"
                  << esc(b.text) << "</a></li>";
            else if (b.kind == ReportBlock::Kind::Heading)
                ++h;
        o << "</ol></nav>\n";
    }
    static const char* const bg[] = {"", "#e7f6ea", "#fff4dc", "#fde4e4"};
    int chartIdx = 0, hIdx = 0, sec = 0, sub = 0;
    bool inGrid = false;  // подряд идущие графики — в сетку по два
    int rtCell = 0;
    for (const auto& b : doc.blocks) {
        if (inGrid && b.kind != ReportBlock::Kind::Chart) {
            o << (rt ? "</tr></table>\n" : "</div>\n");
            inGrid = false;
        }
        switch (b.kind) {
            case ReportBlock::Kind::Heading: {
                std::string t = b.text;
                if (b.level == 1) {
                    t = std::to_string(++sec) + ". " + t;
                    sub = 0;
                } else if (b.level == 2) {
                    t = std::to_string(sec) + "." + std::to_string(++sub) + ". " + t;
                }
                const int lv = std::clamp(b.level, 1, 3);
                o << "<h" << lv << " id=\"h" << hIdx++ << "\">" << esc(t) << "</h" << lv << ">\n";
                break;
            }
            case ReportBlock::Kind::Paragraph: o << "<p>" << esc(b.text) << "</p>\n"; break;
            case ReportBlock::Kind::Note: {
                static const char* const lab[] = {"Примечание", "Предупреждение", "Ошибка"};
                const int s = std::clamp(b.severity, 0, 2);
                if (rt) {
                    static const char* const col[] = {"#f2f7fd", "#fff8e6", "#fdecec"};
                    o << "<table width=\"100%\" cellpadding=\"6\" cellspacing=\"0\" border=\"0\"><tr><td bgcolor=\"" << col[s] << "\"><b>"
                      << lab[s] << ".</b> " << esc(b.text) << "</td></tr></table>\n";
                } else {
                    o << "<div class=\"note s" << s << "\"><b>" << lab[s] << ".</b> " << esc(b.text) << "</div>\n";
                }
                break;
            }
            case ReportBlock::Kind::Table: {
                const auto& t = b.table;
                // Для печати (rich text) широкая таблица делится на части: первый столбец повторяется, иначе на A4 числа
                // переносятся по цифрам. В браузере таблица целиком (прокрутка).
                const size_t ncol = t.header.size();
                const size_t per = rt ? std::max<size_t>(2, ho.maxColumns) : std::max<size_t>(ncol, 1);
                const bool split = rt && ncol > per;
                // части примерно поровну (10 столбцов → 1+5 и 1+4, а не 1+8 и 1+1)
                const size_t parts = split ? (ncol - 1 + per - 2) / (per - 1) : 1;
                const size_t step = split ? (ncol - 1 + parts - 1) / parts : std::max<size_t>(ncol, 1);
                for (size_t c0 = split ? 1 : 0; c0 < std::max<size_t>(ncol, 1); c0 += step) {
                    std::vector<size_t> cols;
                    if (split) {
                        cols.push_back(0);
                        for (size_t k = c0; k < ncol && k < c0 + step; ++k) cols.push_back(k);
                    } else {
                        for (size_t k = 0; k < ncol; ++k) cols.push_back(k);
                    }
                    o << (rt ? "<table border=\"1\" cellspacing=\"0\" cellpadding=\"3\" style=\"border-collapse:collapse\">" : "<table>");
                    if (!t.caption.empty())
                        o << "<caption>" << (rt ? "<b>" : "") << esc(t.caption) << (split && c0 > 1 ? " (продолжение)" : "") << (rt ? "</b>" : "")
                          << "</caption>";
                    o << "<tr>";
                    for (size_t k : cols) o << (rt ? "<th bgcolor=\"#f2f5f9\">" : "<th>") << esc(t.header[k]) << "</th>";
                    o << "</tr>\n";
                    for (size_t i = 0; i < t.rows.size(); ++i) {
                        const int cls = i < t.rowClass.size() ? std::clamp(t.rowClass[i], 0, 3) : 0;
                        o << "<tr" << (!rt && cls ? " class=\"c" + std::to_string(cls) + "\"" : "") << ">";
                        for (size_t k : cols) {
                            const std::string& cell = k < t.rows[i].size() ? t.rows[i][k] : std::string();
                            const bool n = t.numericColumns && k > 0 && numericCell(cell);
                            o << "<td";
                            if (rt) {
                                if (cls) o << " bgcolor=\"" << bg[cls] << "\"";
                                if (n) o << " align=\"right\" nowrap";
                            } else if (n) {
                                o << " class=\"n\"";
                            }
                            o << ">" << esc(cell) << "</td>";
                        }
                        o << "</tr>\n";
                    }
                    o << "</table>\n";
                    if (!split) break;
                }
                break;
            }
            case ReportBlock::Kind::Chart: {
                const int k = chartIdx++;
                if (rt) {
                    // по два графика в строке таблицы: подпись и картинка в одной ячейке не разрываются страницей
                    if (!inGrid) {
                        o << "<table cellspacing=\"0\" cellpadding=\"4\" border=\"0\"><tr>";
                        inGrid = true;
                        rtCell = 0;
                    } else if (rtCell % 2 == 0) {
                        o << "</tr><tr>";
                    }
                    ++rtCell;
                    // подпись под рисунком (как в ГОСТ 2.105): при разрыве страницы подпись не остаётся без рисунка внизу
                    o << "<td valign=\"top\">" << (ho.chart ? ho.chart(k, b.chart) : chartSvg(b.chart)) << "<br><b>Рис. " << (k + 1)
                      << ". " << esc(b.chart.caption) << "</b></td>\n";
                } else {
                    if (!inGrid) {
                        o << "<div class=\"charts\">\n";
                        inGrid = true;
                    }
                    o << "<figure><figcaption>Рис. " << (k + 1) << ". " << esc(b.chart.caption) << "</figcaption>"
                      << (ho.chart ? ho.chart(k, b.chart) : chartSvg(b.chart)) << "</figure>\n";
                }
                break;
            }
        }
    }
    if (inGrid) o << (rt ? "</tr></table>\n" : "</div>\n");
    o << "<p" << (rt ? "" : " class=\"sub\"") << ">Отчёт сформирован программой " << esc(doc.program) << ".</p>\n";
    o << "</body></html>\n";
    return o.str();
}

void writeHtmlReport(const ReportDocument& doc, const std::string& path) {
    if (fs::path(path).has_parent_path()) fs::create_directories(fs::path(path).parent_path());
    std::ofstream f(path, std::ios::binary);
    if (!f) throw std::runtime_error("отчёт: не удалось записать " + path);
    f << renderHtml(doc);
    if (!f) throw std::runtime_error("отчёт: ошибка записи " + path);
}

}  // namespace vtol::core
